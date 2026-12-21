"""Score observed and shifted eclipse templates on TESS photometry."""

import numpy as np


def score(t, y, x):
    # Phase-bin at ~33 s; sliding sums of points and flux within fixed windows
    n = 50000
    p, ep, off, w1, w2, h1, h2 = x
    idx = np.round(((t - ep) % p) / p * n).astype(int) % n

    def box(a, width):
        half = int(round(width / p * n))
        ext = np.r_[a[-half:], a, a[:half]]
        cs = np.cumsum(np.r_[0, ext], dtype=float)
        return cs[2 * half + 1 :] - cs[: -2 * half - 1]

    ans = []
    for gap, h in [(0, w1 * 0.6), (off, w2 * 0.6)]:
        b = (idx - round(gap / p * n)) % n
        count = box(np.bincount(b, minlength=n), h)
        tot = box(np.bincount(b, weights=y, minlength=n), h)
        ans.append((tot, count))
    return ans


def ttest(d, x, col):
    rng = np.random.default_rng(477)
    scores = []
    for sec, a in d.groupby("sector"):
        t = a.t.values
        y = a[col].values
        sig = max(0.05, 1.4826 * np.median(abs(y - np.median(y))))
        y = np.clip(y - np.median(y), -6 * sig, 6 * sig)
        s = score(t, y, x)
        scores.append(np.array(s) / sig**2)
    scores = np.array(scores)
    offsets = rng.integers(0, scores.shape[-1], size=(len(scores), 30000))
    null = np.stack([np.take(s, sh, axis=2) for s, sh in zip(scores, offsets)]).sum(
        axis=0
    )
    actual = scores.sum(axis=0)
    result = []
    for idx in [[0], [1], [0, 1]]:
        ts, ns = actual[idx].sum(axis=0)
        ref = ts[0] / np.sqrt(ns[0]) if ns[0] > 1.0e-10 else np.inf
        sums, counts = null[idx].sum(axis=0)
        mock = sums / np.sqrt(counts.clip(min=1.0e-10))
        result.extend(
            [
                round(-ts[0] / ns[0], 3) if ns[0] > 1.0e-10 else np.nan,
                int(sum(mock <= ref)),
            ]
        )
    return result
