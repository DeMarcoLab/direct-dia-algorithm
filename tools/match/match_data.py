"""Files of the matching network: reads what `fastdia-match extract` writes (include/fastdia/match_io.hpp)."""
import json
import os
import queue
import threading

import numpy as np

CHANNELS, CYCLES, FRAGMENTS = 15, 21, 12
SIGNAL_BYTES = 1010
ION_FORMAT = 2  # extracts of format 1 have no ion numbers: enough for the set network, not for the graph network
ROW = np.dtype({
    "names": ["lib_row", "peptide", "fold", "apex", "window", "rt", "rt_err", "label_rt", "selection", "quantity",
              "decoy", "entrapment", "rank", "charge", "n_fragments", "n_matched"],
    "formats": ["<i8", "<u8", "<u4", "<i4", "<i4", "<f4", "<f4", "<f4", "<f4", "<f4", "u1", "u1", "u1", "u1", "u1", "u1"],
    "offsets": [0, 8, 16, 20, 24, 28, 32, 36, 40, 44, 48, 49, 50, 51, 52, 53],
    "itemsize": 64})


class Extract:
    """One run's candidate peaks. `signal` is what the network sees; `rows` is bookkeeping."""

    def __init__(self, prefix):
        with open(prefix + ".json") as f:
            self.info = json.load(f)
        if self.info["signal_bytes"] != SIGNAL_BYTES or self.info["row_bytes"] != ROW.itemsize:
            raise SystemExit(f"error: {prefix} was written by another version of fastdia-match; extract again")
        self.prefix = prefix
        self.rows = np.fromfile(prefix + ".rows.bin", dtype=ROW)
        n = self.info["rows"]
        if len(self.rows) != n or os.path.getsize(prefix + ".x.bin") != n * SIGNAL_BYTES:
            raise SystemExit(f"error: {prefix} is incomplete; delete its .json and extract again")
        self.signal = np.memmap(prefix + ".x.bin", dtype=np.uint8, mode="r", shape=(n, SIGNAL_BYTES)) if n else \
            np.zeros((0, SIGNAL_BYTES), np.uint8)

    def scalars(self):
        """RT error in units of the run's own RT tolerance, and the precursor charge."""
        return np.stack([self.rows["rt_err"] / self.info["rt_tol"], self.rows["charge"].astype(np.float32)], 1).astype(np.float32)

    def close(self):
        """Lets go of the signal file (Windows cannot delete a file that is still mapped)."""
        if isinstance(self.signal, np.memmap):
            self.signal._mmap.close()
        self.signal = None


def example_labels(rows, rt_tol):
    """1 = the reported peak of a reported precursor, 0 = decoy or a clearly different peak of a reported precursor,
    -1 = not an example. A target nobody reported may still be there, so it is never a wrong example."""
    y = np.full(len(rows), -1, np.int8)
    y[rows["decoy"] == 1] = 0
    lab = np.flatnonzero((rows["decoy"] == 0) & (rows["entrapment"] == 0) & np.isfinite(rows["label_rt"]))
    dist = np.abs(rows["rt"][lab] - rows["label_rt"][lab])
    y[lab[dist > 3 * rt_tol]] = 0
    order = np.lexsort((dist, rows["lib_row"][lab]))
    first = np.r_[True, np.diff(rows["lib_row"][lab][order]) != 0] if len(order) else np.zeros(0, bool)
    best = order[first]
    y[lab[best[dist[best] <= rt_tol]]] = 1
    return y


def half_of(fold):
    """Peptides are split in two halves by their last 7 residues. Network k never trains on half k, and only scores
    half k, so no reported peptide was ever seen by the network that scored it."""
    return (fold & 1).astype(np.int8)


def is_validation(fold):
    return (fold >> 1) % 20 == 0


class TrainingSet:
    def __init__(self, prefixes, rt_tol, shard_gb=4.0, seed=1, unlabelled=False):
        """`unlabelled`: every peak except entrapment, for learning without labels; y = -1 where there is no label."""
        self.seed, self.runs, self.n, self.positives = seed, [], 0, 0
        self.shard_rows = max(1, int(shard_gb * 1e9 / SIGNAL_BYTES))
        for p in prefixes:
            e = Extract(p)
            y = example_labels(e.rows, rt_tol)
            keep = np.flatnonzero(e.rows["entrapment"] == 0) if unlabelled else np.flatnonzero(y >= 0)
            self.runs.append((p, keep, y[keep].astype(np.float32), e.rows["fold"][keep], e.scalars()[keep]))
            self.n += len(keep)
            self.positives += int((y == 1).sum())
            e.close()

    def _load(self, members, keep_fold):
        parts = []
        for r in members:
            p, idx, y, fold, sc = self.runs[r]
            m = keep_fold(fold)
            e = Extract(p)
            parts.append((np.asarray(e.signal[idx[m]]), sc[m], y[m], half_of(fold[m])))
            e.close()
        return [np.concatenate(v) for v in zip(*parts)]

    def validation(self):
        return self._load(range(len(self.runs)), is_validation)

    def epoch(self, epoch, batch):
        """Shuffled batches. Runs are read a few GB at a time, in a new random order every epoch, one shard ahead."""
        rng = np.random.default_rng([self.seed, epoch])
        shards, cur, size = [], [], 0
        for r in rng.permutation(len(self.runs)):
            if cur and size + len(self.runs[r][1]) > self.shard_rows:
                shards.append(cur)
                cur, size = [], 0
            cur.append(r)
            size += len(self.runs[r][1])
        shards.append(cur)
        q = queue.Queue(maxsize=1)

        def reader():
            try:
                for s in shards:
                    q.put(self._load(s, lambda f: ~is_validation(f)))
                q.put(None)
            except BaseException as e:  # handed to the training loop, which raises it
                q.put(e)

        threading.Thread(target=reader, daemon=True).start()
        while True:
            d = q.get()
            if d is None:
                return
            if isinstance(d, BaseException):
                raise d
            order = rng.permutation(len(d[2]))
            for a in range(0, len(order), batch):
                i = order[a:a + batch]
                yield [v[i] for v in d]


def best_per_precursor(rows, score):
    """Index of each precursor's highest-scoring candidate."""
    order = np.lexsort((-score, rows["lib_row"]))
    if not len(order):
        return order
    return order[np.r_[True, np.diff(rows["lib_row"][order]) != 0]]


def qvalues(score, decoy):
    order = np.argsort(-score, kind="stable")
    d = decoy[order].astype(np.float64)
    fdr = np.cumsum(d) / np.maximum(np.cumsum(1 - d), 1)
    q = np.empty(len(score))
    q[order] = np.minimum.accumulate(fdr[::-1])[::-1]
    return q
