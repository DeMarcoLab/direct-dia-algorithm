"""Quick test of the hidden-channel prediction on made-up peaks with MS1 (the simulated runs have none). Under a minute.

    python tools/match/test_denoise.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch  # noqa: E402

from match_data import CHANNELS, CYCLES, FRAGMENTS  # noqa: E402
from match_denoise import Denoiser, choose_hidden, hide_channels  # noqa: E402
from match_net import NETWORKS  # noqa: E402


def peaks(n, real):
    """Real: all channels share one elution profile, in the predicted proportions. Not real: the same kind of peaks, each
    channel at its own time."""
    t = torch.arange(CYCLES).float()[None, None]
    shift = torch.rand(n, 1, 1) * 2 - 1
    if not real:
        shift = torch.rand(n, CHANNELS, 1) * 16 - 8
    pred = torch.rand(n, CHANNELS) * 0.9 + 0.1
    top = 2 ** (torch.rand(n, 1, 1) * 6 + 10)
    inten = top * pred[..., None] * torch.exp(-0.5 * ((t - 10 - shift) / 1.5) ** 2) * torch.exp(0.2 * torch.randn(n, CHANNELS, CYCLES))
    inten = inten * (inten > 60)
    kind = torch.randint(1, 3, (n, CHANNELS))
    kind[:, FRAGMENTS:] = 3
    kind[::3, 9:FRAGMENTS] = 0
    here = (kind > 0)[..., None]
    return {"logi": torch.log2(1 + inten) * here, "pred": pred * here[..., 0], "ppm": (torch.rand(n, CHANNELS, CYCLES) - 0.5) * (inten > 0) * here,
            "kind": kind, "ion": torch.randint(1, 10, (n, CHANNELS)).float() * (kind < 3), "length": torch.full((n,), 11.0),
            "fcharge": torch.ones(n, CHANNELS), "rt": torch.zeros(n), "charge": torch.full((n,), 2.0)}


def main():
    torch.manual_seed(0)
    torch.set_num_threads(min(4, os.cpu_count() or 1))
    for name in NETWORKS:
        den = Denoiser(NETWORKS[name](d=32, layers=2, conv=16))
        # 1. nothing of a hidden channel gets through: other values there, same prediction
        s = peaks(64, True)
        hide = choose_hidden(s)
        assert (hide.sum(1) > 0).all() and not (hide & (s["kind"] == 0)).any()
        assert set(hide[:, FRAGMENTS:].sum(1).tolist()) == {0, 1, 3}, "one isotope, all isotopes and fragments must all occur"
        other = dict(s)
        other["logi"] = torch.where(hide[..., None], torch.rand_like(s["logi"]) * 25, s["logi"])
        other["ppm"] = torch.where(hide[..., None], torch.rand_like(s["ppm"]), s["ppm"])
        den.eval()
        with torch.no_grad():
            for a, b in zip(den(s, hide), den(other, hide)):
                assert torch.equal(a, b), f"{name}: the hidden channel leaks into its own prediction"
            assert hide_channels(s, hide)["logi"][hide].abs().max() == 0
        # 2. it learns: MS1 and fragments of a real peak become predictable, those of unrelated channels much less
        den.train()
        opt = torch.optim.AdamW(den.parameters(), 3e-3)
        for _ in range(250):
            s = {k: torch.cat([a, b]) for (k, a), b in zip(peaks(96, True).items(), peaks(96, False).values())}
            loss = den.training_loss(s, choose_hidden(s))
            opt.zero_grad()
            loss.backward()
            opt.step()
        den.eval()
        real, false = (den.errors(peaks(300, r)) for r in (True, False))
        there = peaks(300, True)["kind"] > 0
        for what, at in (("fragments", slice(0, FRAGMENTS)), ("MS1", slice(FRAGMENTS, None))):
            a, b = (e[:, at, 0].sum() / there[:, at].sum() for e in (real, false))
            print(f"{name}: hidden {what}: error {a:.3f} in real peaks, {b:.3f} in unrelated traces")
            assert a < 0.6 * b, f"{name}: hidden {what} of a real peak is not predicted better"
        # 3. the errors of a peak do not depend on what else is in the batch, and absent channels have none
        s = peaks(40, True)
        e = den.errors(s, batch=64)
        assert torch.allclose(e[:7], den.errors({k: v[:7] for k, v in s.items()}), atol=1e-4) and (e[s["kind"] == 0] == 0).all()
    print("hidden-channel test passed")


if __name__ == "__main__":
    main()
