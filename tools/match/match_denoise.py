"""Learning without labels, after Noise2Void (Krull et al., CVPR 2019): hide one part of the data, predict it from the rest.

There, one pixel is hidden and predicted from its neighbours. Here the "pixels" are the 15 channels of a candidate peak. One
fragment, or MS1, is hidden, and its trace is predicted from the other channels. The noise of two channels is independent, so
only what they share, the peptide, can be predicted. Not over time: a weak peak is only one or two cycles wide.

Two uses:
  pretrain  the matching network starts from weights that already know how the channels of a peptide belong together
  errors    how wrong the prediction was, per channel, is an extra input of the matching network
"""
import torch
import torch.nn as nn
import torch.nn.functional as nnf

from match_data import CHANNELS, CYCLES, FRAGMENTS

APEX = CYCLES // 2
ERROR_VALUES = 3


def hide_channels(s, hide):
    """The hidden channels lose their signal before anything is computed from it: the summed trace of the other
    fragments, the shares, the strongest points and the correlations are then all made without them."""
    return {**s, "logi": s["logi"].masked_fill(hide[..., None], 0.0), "ppm": s["ppm"].masked_fill(hide[..., None], 0.0)}


def choose_hidden(s, ms1_share=0.4):
    """One fragment, or MS1 in `ms1_share` of the peaks that have it: half of those times one isotope, else all three."""
    kind, dev = s["kind"], s["kind"].device
    n = len(kind)
    ms1 = (kind[:, FRAGMENTS:] > 0).all(1) & (torch.rand(n, device=dev) < ms1_share)
    whole = torch.rand(n, device=dev) < 0.5
    pick = torch.rand(n, CHANNELS, device=dev).masked_fill(kind == 0, -1.0)
    pick[:, FRAGMENTS:][~ms1] = -1.0
    pick[:, :FRAGMENTS][ms1] = -1.0
    hide = nnf.one_hot(pick.argmax(1), CHANNELS).bool()
    hide[:, FRAGMENTS:] |= (ms1 & whole)[:, None]
    return hide & (kind > 0)


class Denoiser(nn.Module):
    """A matching network whose score is replaced by a prediction of the hidden channels."""

    def __init__(self, body):
        super().__init__()
        d = body.args["d"]
        self.body = body
        self.hidden = nn.Parameter(torch.randn(2, d) * 0.02)      # "this fragment / this isotope is hidden"
        self.read = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, d), nn.GELU(), nn.Linear(d, 2 * CYCLES))

    def forward(self, s, hide):
        """For every channel and cycle: the logit that there is signal, and its log2 intensity / 4 relative to the
        strongest visible fragment point, whose log2 is returned as `level`."""
        v = hide_channels(s, hide)
        on = v["kind"][:, :FRAGMENTS] > 0
        level = (v["logi"][:, :FRAGMENTS] * on[..., None]).amax((1, 2))
        mark = torch.cat([self.hidden[0].expand(FRAGMENTS, -1), self.hidden[1].expand(CHANNELS - FRAGMENTS, -1)])
        h = self.body.encode(v, hide[..., None] * mark)[:, 1:]
        out = self.read(h).float().view(len(hide), CHANNELS, 2, CYCLES)
        return out[:, :, 0], out[:, :, 1], level

    def losses(self, s, hide):
        """Per channel: loss of the signal / no signal guess, intensity loss, and the signed intensity error at the apex."""
        there, height, level = self(s, hide)
        seen = s["logi"] > 0
        true = ((s["logi"] - level[:, None, None]) / 4.0).clamp(-4, 2)
        guess = nnf.binary_cross_entropy_with_logits(there, seen.float(), reduction="none").mean(2)
        off = (true - height) * seen
        size = nnf.smooth_l1_loss(off, torch.zeros_like(off), reduction="none", beta=0.25).sum(2) / seen.sum(2).clamp_min(1)
        apex = slice(APEX - 2, APEX + 3)
        sign = off[..., apex].sum(2) / seen[..., apex].sum(2).clamp_min(1)
        return guess, size, sign, there

    def training_loss(self, s, hide):
        """Fragments and MS1 count the same, or twelve fragments would drown out MS1."""
        guess, size, _, _ = self.losses(s, hide)
        total = guess.sum() * 0.0
        for part in (hide[:, :FRAGMENTS], hide[:, FRAGMENTS:]):
            at = slice(0, FRAGMENTS) if part.shape[1] == FRAGMENTS else slice(FRAGMENTS, None)
            total = total + ((guess + size)[:, at] * part).sum() / part.sum().clamp_min(1)
        return total

    @torch.no_grad()
    def errors(self, s, batch=16384):
        """Every fragment hidden in turn, then the three isotopes together: N x channels x 3 values. Up to 13 passes."""
        kind = s["kind"]
        row, chan = torch.nonzero(kind[:, :FRAGMENTS] > 0, as_tuple=True)
        ms1 = torch.nonzero((kind[:, FRAGMENTS:] > 0).any(1)).squeeze(1)
        rows, chans = torch.cat([row, ms1]), torch.cat([chan, torch.full_like(ms1, FRAGMENTS)])
        out = torch.zeros(len(kind), CHANNELS, ERROR_VALUES, device=kind.device)
        for a in range(0, len(rows), batch):
            r, c = rows[a:a + batch], chans[a:a + batch]
            part = {k: v[r] for k, v in s.items()}
            hide = nnf.one_hot(c, CHANNELS).bool()
            hide[:, FRAGMENTS:] = (c == FRAGMENTS)[:, None]
            hide &= part["kind"] > 0
            guess, size, sign, _ = self.losses(part, hide)
            e = torch.stack([guess.clamp(0, 4), size.clamp(0, 4), sign.clamp(-4, 4)], 2)
            i, j = torch.nonzero(hide, as_tuple=True)
            out[r[i], j] = e[i, j]
        return out


@torch.no_grad()
def explained(denoiser, batches, y):
    """What the predictions are worth on peptides that were set aside, for reported peaks and for wrong ones (decoys and
    other peaks). For fragments and MS1 separately:
      signal_explained_percent   how much better than knowing only how often a cycle has signal; 0 = nothing learned
      invented_percent           empty points within one cycle of the apex where it expects signal. High for wrong peaks
                                 would mean that it makes noise look like a peak
    `batches` yields decoded inputs in the order of `y`."""
    got = {}
    at = 0
    denoiser.eval()
    for s in batches:
        n, dev = len(s["kind"]), s["kind"].device
        t = torch.from_numpy(y[at:at + n]).to(dev)
        at += n
        frag = torch.zeros(n, CHANNELS, dtype=torch.bool, device=dev)
        r = torch.rand(n, FRAGMENTS, device=dev).masked_fill(s["kind"][:, :FRAGMENTS] == 0, -1.0)
        frag[torch.arange(n, device=dev), r.argmax(1)] = True
        iso = torch.zeros_like(frag)
        iso[:, FRAGMENTS:] = s["kind"][:, FRAGMENTS:] > 0
        for what, hide in (("fragments", frag & (s["kind"] > 0)), ("MS1", iso)):
            if not hide.any():
                continue
            _, _, _, there = denoiser.losses(s, hide)
            seen = s["logi"] > 0
            for name, m in (("reported peaks", t == 1), ("wrong peaks", t == 0)):
                h = hide & m[:, None]
                p, z = there[h], seen[h]                  # hidden channels x cycles
                if not len(p):
                    continue
                near = slice(APEX - 1, APEX + 2)
                g = got.setdefault((what, name), [0, torch.zeros(CYCLES, device=dev), 0.0, 0.0, 0.0])
                g[0] += len(p)
                g[1] += z.float().sum(0)
                g[2] += float(nnf.binary_cross_entropy_with_logits(p, z.float(), reduction="sum"))
                g[3] += float(((p[:, near] > 0) & ~z[:, near]).sum())
                g[4] += float((~z[:, near]).sum())
    out = []
    for (what, name), (n, k, loss, invented, empty) in got.items():
        f = (k / n).clamp(1e-6, 1 - 1e-6)
        base = float(-n * (f * f.log() + (1 - f) * (1 - f).log()).sum())
        out.append({"hidden": what, "peaks": name, "channels": n, "signal_explained_percent": round(100 * (1 - loss / max(base, 1e-9)), 1),
                    "invented_percent": round(100 * invented / max(1.0, empty), 1)})
    return out
