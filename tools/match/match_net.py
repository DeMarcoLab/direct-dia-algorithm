"""The matching networks: does this raw signal come from this library entry?

Two of them, trained and tested in the same way so that they can be compared:
  set    MatchNet: the fragments are a set; nothing says which fragments are neighbours in the peptide
  graph  GraphNet: the fragments are the nodes of a graph; the edges say how two of them are related in the peptide
         (neighbouring ions, a b/y pair from one break) and whether they rise and fall together

MatchNet sees one candidate peak: for each predicted fragment (and three MS1 isotopes) the raw trace around the apex, the mass
error of every point, and what the library predicted (relative intensity, b or y, charge), plus how far the peak is from
the predicted retention time. It does not see the sequence, any m/z, the protein, the species or a hand-made score.
GraphNet also sees where each fragment breaks the peptide, but not which residues are there.

Fragments are a set: each one is encoded by the same small convolution, then a transformer compares them with each other.
"""
import math

import torch
import torch.nn as nn

from match_data import CHANNELS, CYCLES, FRAGMENTS, SIGNAL_BYTES

APEX = CYCLES // 2


def decode(raw, scalars):
    """Bytes of MatchSignal (N x 1010, uint8) -> the network's inputs, on whichever device `raw` is."""
    n, k = raw.shape[0], CHANNELS * CYCLES
    assert raw.shape[1] == SIGNAL_BYTES
    u16 = raw[:, 0:2 * k + 2 * CHANNELS:2].float() + 256.0 * raw[:, 1:2 * k + 2 * CHANNELS:2].float()
    o = 2 * k + 2 * CHANNELS
    ppm = raw[:, o:o + k].to(torch.int8).float() / 127.0
    kind = raw[:, o + k:o + k + CHANNELS].long()
    return {"logi": (u16[:, :k] / 1600.0).view(n, CHANNELS, CYCLES),   # log2(1 + intensity)
            "pred": u16[:, k:] / 65535.0,
            "ppm": ppm.view(n, CHANNELS, CYCLES),
            "kind": kind & 3,
            "ion": (kind >> 2).float(),                                # 3 for b3 or y3
            "length": raw[:, o + k + 2 * CHANNELS].float(),            # residues of the peptide
            "fcharge": raw[:, o + k + CHANNELS:o + k + 2 * CHANNELS].float(),
            "rt": scalars[:, 0],                                       # RT error / RT tolerance of the run
            "charge": scalars[:, 1]}


class MatchNet(nn.Module):
    def __init__(self, d=128, layers=3, heads=4, conv=48, dropout=0.1, errors=False):
        super().__init__()
        self.args = dict(d=d, layers=layers, heads=heads, conv=conv, dropout=dropout, errors=errors)
        if errors:  # each channel's prediction errors (match_denoise.py)
            self.errors = nn.Linear(3, d)
        self.trace = nn.Sequential(nn.Conv1d(6, conv, 5, padding=2), nn.GELU(), nn.Conv1d(conv, conv, 3, padding=1), nn.GELU(),
                                   nn.Flatten(), nn.Linear(conv * CYCLES, d))
        self.entry = nn.Sequential(nn.Linear(9, d), nn.GELU(), nn.Linear(d, d))
        self.whole = nn.Sequential(nn.Linear(8, d), nn.GELU(), nn.Linear(d, d))
        layer = nn.TransformerEncoderLayer(d, heads, 2 * d, dropout, "gelu", batch_first=True, norm_first=True)
        self.compare = nn.TransformerEncoder(layer, layers, enable_nested_tensor=False)
        self.out = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))

    def tokens(self, s):
        """The peak and its channels as vectors, which of them are absent, and each channel's own trace shape."""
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
        return tokens, absent, own

    def encode(self, s, extra=None):
        """The peak (first) and its channels after they have looked at each other. `extra` is added to the channels."""
        tokens, absent, _ = self.tokens(s)
        if extra is not None:
            tokens = torch.cat([tokens[:, :1], tokens[:, 1:] + extra], 1)
        return self.compare(tokens, src_key_padding_mask=absent)

    def forward(self, s, errors=None):
        extra = self.errors(errors) if errors is not None else None
        return self.out(self.encode(s, extra)[:, 0]).squeeze(1).float()


# ---------------------------------------------------------------- the graph

EDGE_FEATURES = 15


def break_site(s):
    """After which residue each fragment breaks the peptide: b3 of a 10-residue peptide after 3, y3 after 7."""
    return torch.where(s["kind"] == 1, s["ion"], s["length"][:, None] - s["ion"])


def correlation(x):
    """Correlation of every channel's trace with every other's: N x channels x cycles -> N x channels x channels."""
    x = x - x.mean(2, keepdim=True)
    x = x / (x.square().sum(2, keepdim=True) + 1e-6).sqrt()
    return x @ x.transpose(1, 2)


def edges(s, own):
    """What the graph knows about every pair of nodes (node 0 is the peak as a whole), N x 16 x 16 x EDGE_FEATURES."""
    kind = s["kind"]
    frag = ((kind == 1) | (kind == 2))
    iso = kind == 3
    both = frag[:, :, None] & frag[:, None]
    site = break_site(s)
    apart = (site[:, :, None] - site[:, None]).abs()
    series = kind[:, :, None] == kind[:, None]
    charge = s["fcharge"][:, :, None] == s["fcharge"][:, None]
    mass = s["ppm"][:, :, APEX - 1:APEX + 2].mean(2)
    shape = own.sqrt()
    near = shape[:, :, APEX - 4:APEX + 5]
    f = torch.stack([
        (both & series & (apart == 0)).float(),          # the same ion with another charge
        (both & series & (apart == 1)).float(),          # neighbours: b3 and b4
        (both & series & (apart == 2)).float(),
        (both & ~series & (apart == 0)).float(),         # a pair: b3 and y7 of a 10-residue peptide
        (both & ~series & (apart == 1)).float(),
        both * torch.exp(-apart / 3.0),
        (both & series).float(),
        (both & charge).float(),
        both.float(),
        (frag[:, :, None] & iso[:, None]).float(),
        (iso[:, :, None] & frag[:, None]).float(),
        (iso[:, :, None] & iso[:, None]).float(),
        correlation(shape),                              # rise and fall together, over the whole trace ...
        correlation(near),                               # ... and close to the apex
        (mass[:, :, None] - mass[:, None]).abs()], 3)
    present = kind > 0
    f = f * (present[:, :, None] & present[:, None])[..., None]
    return nn.functional.pad(f, (0, 0, 1, 0, 1, 0))      # the peak node is linked to all, with nothing to say about it


class GraphLayer(nn.Module):
    """Every node gathers from the others. How much it listens to a node depends on both nodes and on their edge, and the
    edge itself is part of what it hears."""

    def __init__(self, d, heads, edge, dropout):
        super().__init__()
        self.heads = heads
        self.norm1, self.norm2 = nn.LayerNorm(d), nn.LayerNorm(d)
        self.qkv, self.mix = nn.Linear(d, 3 * d), nn.Linear(d, d)
        self.listen, self.hear = nn.Linear(edge, heads), nn.Linear(heads * edge, d)
        self.feed = nn.Sequential(nn.Linear(d, 2 * d), nn.GELU(), nn.Dropout(dropout), nn.Linear(2 * d, d))
        self.drop = nn.Dropout(dropout)

    def forward(self, h, e, absent):
        n, m, d = h.shape
        q, k, v = self.qkv(self.norm1(h)).view(n, m, 3, self.heads, -1).permute(2, 0, 3, 1, 4)
        a = (q @ k.transpose(2, 3)).float() / math.sqrt(q.shape[3]) + self.listen(e).permute(0, 3, 1, 2).float()
        a = self.drop(a.masked_fill(absent[:, None, None], float("-inf")).softmax(3))
        nodes = (a.to(v.dtype) @ v).transpose(1, 2).reshape(n, m, d)
        links = (a.permute(0, 2, 1, 3).to(e.dtype) @ e).reshape(n, m, -1)      # N x node x heads x edge values
        h = h + self.drop(self.mix(nodes) + self.hear(links))
        return h + self.drop(self.feed(self.norm2(h)))


class GraphNet(MatchNet):
    def __init__(self, d=128, layers=3, heads=4, conv=48, dropout=0.1, edge=32, errors=False):
        super().__init__(d, 0, heads, conv, dropout, errors)
        self.args = dict(d=d, layers=layers, heads=heads, conv=conv, dropout=dropout, edge=edge, errors=errors)
        self.place = nn.Sequential(nn.Linear(4, d), nn.GELU(), nn.Linear(d, d))
        self.edge = nn.Sequential(nn.Linear(EDGE_FEATURES, edge), nn.GELU(), nn.Linear(edge, edge))
        self.compare = nn.ModuleList(GraphLayer(d, heads, edge, dropout) for _ in range(layers))

    def encode(self, s, extra=None):
        h, absent, own = self.tokens(s)
        frag, length = (s["kind"] == 1) | (s["kind"] == 2), s["length"][:, None].clamp_min(1)
        place = torch.stack([break_site(s) / length, s["ion"] / 20.0, length.expand_as(s["ion"]) / 30.0, frag.float()], 2)
        add = self.place(place * frag[..., None])
        h = torch.cat([h[:, :1], h[:, 1:] + (add if extra is None else add + extra)], 1)
        e = self.edge(edges(s, own))
        for layer in self.compare:
            h = layer(h, e, absent)
        return h


NETWORKS = {"set": MatchNet, "graph": GraphNet}


# ---------------------------------------------------------------- changes to the input
# Used in two ways: small ones during training so the network cannot lean on one run's intensity scale or on a peptide's
# exact fingerprint, and drastic ones afterwards (match.py rules) to see which rules the trained network relies on.

def swap_places(s, what):
    """The values of `what` swap places among the fragments of a peptide."""
    r = torch.rand_like(s["pred"][:, :FRAGMENTS]) + 10.0 * (s["kind"][:, :FRAGMENTS] == 0)
    to = r.argsort(1)                                    # a random order of the present fragments, absent ones last
    present_first = (s["kind"][:, :FRAGMENTS] == 0).float().argsort(dim=1, stable=True)
    new = s[what].clone()
    new[:, :FRAGMENTS] = torch.zeros_like(new[:, :FRAGMENTS]).scatter(1, present_first, s[what][:, :FRAGMENTS].gather(1, to))
    return {**s, what: new}


def shuffle_prediction(s):
    """Same signal, wrong predicted intensities."""
    return swap_places(s, "pred")


def shuffle_ions(s):
    """Same signal and intensities, but the ion numbers are mixed up: the graph's neighbours and pairs are wrong."""
    return swap_places(s, "ion")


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
    "ion numbers shuffled": shuffle_ions,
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
