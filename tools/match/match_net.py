"""The matching network: does this raw signal come from this library entry?

It sees one candidate peak: for each predicted fragment (and three MS1 isotopes) the raw trace around the apex, the mass
error of every point, and what the library predicted (relative intensity, b or y, charge), plus how far the peak is from
the predicted retention time. It does not see the sequence, any m/z, the protein, the species or a hand-made score.

Fragments are a set: each one is encoded by the same small convolution, then a transformer compares them with each other.
"""
import math

import torch
import torch.nn as nn

from match_data import CHANNELS, CYCLES, FRAGMENTS

APEX = CYCLES // 2


def decode(raw, scalars):
    """Bytes of MatchSignal (N x 1010, uint8) -> the network's inputs, on whichever device `raw` is."""
    n, k = raw.shape[0], CHANNELS * CYCLES
    u16 = raw[:, 0:2 * k + 2 * CHANNELS:2].float() + 256.0 * raw[:, 1:2 * k + 2 * CHANNELS:2].float()
    o = 2 * k + 2 * CHANNELS
    ppm = raw[:, o:o + k].to(torch.int8).float() / 127.0
    kind = raw[:, o + k:o + k + CHANNELS].long()
    return {"logi": (u16[:, :k] / 1600.0).view(n, CHANNELS, CYCLES),   # log2(1 + intensity)
            "pred": u16[:, k:] / 65535.0,
            "ppm": ppm.view(n, CHANNELS, CYCLES),
            "kind": kind,
            "fcharge": raw[:, o + k + CHANNELS:o + k + 2 * CHANNELS].float(),
            "rt": scalars[:, 0],                                       # RT error / RT tolerance of the run
            "charge": scalars[:, 1]}


class MatchNet(nn.Module):
    def __init__(self, d=128, layers=3, heads=4, conv=48, dropout=0.1):
        super().__init__()
        self.args = dict(d=d, layers=layers, heads=heads, conv=conv, dropout=dropout)
        self.trace = nn.Sequential(nn.Conv1d(6, conv, 5, padding=2), nn.GELU(), nn.Conv1d(conv, conv, 3, padding=1), nn.GELU(),
                                   nn.Flatten(), nn.Linear(conv * CYCLES, d))
        self.entry = nn.Sequential(nn.Linear(9, d), nn.GELU(), nn.Linear(d, d))
        self.whole = nn.Sequential(nn.Linear(8, d), nn.GELU(), nn.Linear(d, d))
        layer = nn.TransformerEncoderLayer(d, heads, 2 * d, dropout, "gelu", batch_first=True, norm_first=True)
        self.compare = nn.TransformerEncoder(layer, layers, enable_nested_tensor=False)
        self.out = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))

    def forward(self, s):
        on = s["kind"] > 0
        logi = s["logi"] * on[..., None]
        inten = torch.exp2(logi) - 1.0
        seen = logi > 0
        # MS2 and MS1 are scaled separately; the reference trace is the sum of the *other* MS2 fragments
        ms2 = torch.zeros_like(on)
        ms2[:, :FRAGMENTS] = True
        top2 = inten[:, :FRAGMENTS].amax((1, 2)) + 1e-6
        top1 = inten[:, FRAGMENTS:].amax((1, 2)) + 1e-6
        top = torch.where(ms2, top2[:, None], top1[:, None])[..., None]
        total = inten[:, :FRAGMENTS].sum(1, keepdim=True)
        others = (total - inten * ms2[..., None]).clamp_min(0)
        others = others / (others.amax(2, keepdim=True) + 1e-6)
        own = inten / (inten.amax(2, keepdim=True) + 1e-6)
        x = torch.stack([logi / 20.0, (inten / top).sqrt(), own, s["ppm"] * seen, seen.float(), others.sqrt()], 2)
        n = x.shape[0]
        t = self.trace(x.flatten(0, 1)).view(n, CHANNELS, -1)

        area = inten[:, :, APEX - 2:APEX + 3].sum(2)
        group = torch.where(ms2, area[:, :FRAGMENTS].sum(1, keepdim=True), area[:, FRAGMENTS:].sum(1, keepdim=True))
        pred = s["pred"] * on
        gpred = torch.where(ms2, pred[:, :FRAGMENTS].sum(1, keepdim=True), pred[:, FRAGMENTS:].sum(1, keepdim=True))
        have, want = (area / (group + 1e-6)).sqrt(), (pred / (gpred + 1e-6)).sqrt()  # observed and predicted share
        e = torch.stack([pred.sqrt(), torch.log(pred + 1e-3) / 7.0, have, want, 4.0 * (have - want), (s["kind"] == 1).float(),
                         (s["kind"] == 2).float(), (s["kind"] == 3).float(), s["fcharge"] / 4.0], 2)
        rt = s["rt"].clamp(-3, 3)
        z = s["charge"]
        w = torch.stack([rt, rt.abs(), torch.log2(1 + top2) / 20.0, torch.log2(1 + top1) / 20.0, on[:, :FRAGMENTS].float().mean(1),
                         (z <= 2).float(), (z == 3).float(), (z >= 4).float()], 1)
        tokens = torch.cat([self.whole(w)[:, None], t + self.entry(e)], 1)
        absent = torch.cat([torch.zeros_like(on[:, :1]), ~on], 1)
        return self.out(self.compare(tokens, src_key_padding_mask=absent)[:, 0]).squeeze(1).float()


# ---------------------------------------------------------------- changes to the input
# Used in two ways: small ones during training so the network cannot lean on one run's intensity scale or on a peptide's
# exact fingerprint, and drastic ones afterwards (match.py rules) to see which rules the trained network relies on.

def shuffle_prediction(s):
    """The predicted intensities swap places among the fragments: same signal, wrong prediction."""
    r = torch.rand_like(s["pred"][:, :FRAGMENTS]) + 10.0 * (s["kind"][:, :FRAGMENTS] == 0)
    to = r.argsort(1)                                    # a random order of the present fragments, absent ones last
    present_first = (s["kind"][:, :FRAGMENTS] == 0).float().argsort(dim=1, stable=True)
    new = s["pred"].clone()
    new[:, :FRAGMENTS] = torch.zeros_like(new[:, :FRAGMENTS]).scatter(1, present_first, s["pred"][:, :FRAGMENTS].gather(1, to))
    return {**s, "pred": new}


def augment(s):
    n, dev = s["pred"].shape[0], s["pred"].device
    s = dict(s)
    # another loading or gain: all intensities x 0.5-2 (points with no signal stay empty)
    shift = (torch.rand(n, 1, 1, device=dev) * 2 - 1)
    s["logi"] = torch.where(s["logi"] > 0, (s["logi"] + shift).clamp_min(0.1), s["logi"])
    s["pred"] = (s["pred"] * torch.exp(0.15 * torch.randn_like(s["pred"]))).clamp(0, 1.5)
    kind = s["kind"].clone()
    kind[torch.rand(n, device=dev) < 0.1, FRAGMENTS:] = 0                    # no MS1
    drop = (torch.rand(n, 1, device=dev) < 0.3) & (torch.rand(n, FRAGMENTS, device=dev) < 0.15)
    kind[:, :FRAGMENTS][drop] = 0                                            # some fragments not predicted
    s["kind"] = kind
    return s


def shift_traces(s):
    """Every fragment's trace is moved 3-7 cycles on its own: same peaks, no longer eluting together."""
    n, dev = s["pred"].shape[0], s["pred"].device
    by = torch.randint(3, 8, (n, CHANNELS), device=dev) * (torch.randint(0, 2, (n, CHANNELS), device=dev) * 2 - 1)
    idx = (torch.arange(CYCLES, device=dev)[None, None] + by[..., None]) % CYCLES
    return {**s, "logi": s["logi"].gather(2, idx), "ppm": s["ppm"].gather(2, idx)}


def no_ms1(s):
    kind = s["kind"].clone()
    kind[:, FRAGMENTS:] = 0
    return {**s, "kind": kind}


def flat_prediction(s):
    pred = s["pred"].clone()
    pred[:, :FRAGMENTS] = 0.5
    return {**s, "pred": pred}


RULES = {
    "nothing changed": lambda s: s,
    "predicted intensities shuffled": shuffle_prediction,
    "predicted intensities all equal": flat_prediction,
    "fragments no longer elute together": shift_traces,
    "mass errors random within the tolerance": lambda s: {**s, "ppm": torch.rand_like(s["ppm"]) * 2 - 1},
    "predicted retention time shifted by one tolerance": lambda s: {**s, "rt": s["rt"] + 1.0},
    "MS1 removed": no_ms1,
}


def autocast(device):
    """bfloat16 on GPUs that have it (A6000 does), plain float32 on the CPU."""
    on = device.type == "cuda" and torch.cuda.is_bf16_supported()
    return torch.autocast(device.type, torch.bfloat16, enabled=on)


def learning_rate(step, total, peak):
    warm = max(1, min(1000, total // 20))
    if step < warm:
        return peak * (step + 1) / warm
    return peak * (0.01 + 0.99 * 0.5 * (1 + math.cos(math.pi * (step - warm) / max(1, total - warm))))
