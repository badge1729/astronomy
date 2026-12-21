import glob
import time
from pathlib import Path

import numpy as np
import pandas as pd


def ph(w, p):
    return w - np.rint(w / p) * p


def search(A):
    t, y, e, b = A.T
    ok = (y >= 0.095) & (y / e >= 3.8)
    h = np.where(ok)[0]
    wt = np.minimum(y[h] / e[h], 15) * np.sqrt(np.minimum(y[h], 0.5))
    order = h[np.argsort(-wt)]
    top = order[np.sort(np.unique(t[order].astype(int), return_index=True)[1])]
    if len(top) < 6 or len(top) > 60:
        return
    nn = len(top)
    top = top[:16]
    x = t[top]
    n = len(x)
    # Try integer cycle counts between deep outliers on different nights
    ps = []
    refs = []
    for i in range(2):
        span = abs(x - x[i])
        for j in np.argsort(-span[: min(10, n)])[: min(5, n - 1)]:
            m = span[j]
            p = m / np.arange(max(1, int(np.ceil(m / 35))), int(m / 4) + 1)
            ps.append(p)
            refs.append(np.full(len(p), x[i]))
    p = np.concatenate(ps)
    u = np.concatenate(refs)
    if len(p) < 2:
        return
    F = ph(x[None, :] - u[:, None], p[:, None])
    w = np.clip(0.07 * (p / 7) ** 0.33, 0.058, 0.118)
    score = np.sum(np.clip(1 - abs(F) / (2 * w[:, None]), 0, 1), axis=1)
    sel = np.where(score >= max(2.8, 0.55 * score.max()))[0]
    if not len(sel):
        return
    sel = sel[np.argsort(-score[sel])[:75]]
    p = p[sel]
    u = u[sel]
    F = F[sel]
    w = w[sel]
    # cluster other nights around a second phase
    m = abs(F) / p[:, None]
    L = (m > 0.12) & (m < 0.476)
    dif = ph(F[:, :, None] - F[:, None, :], p[:, None, None])
    val = np.maximum(1 - abs(dif) / (w * 2.5)[:, None, None], 0).sum(axis=2) * L
    j = np.argmax(val, axis=1)
    score = score[sel] + np.max(val, axis=1)
    v = F[np.arange(len(p)), j]
    sel = np.where((score > max(0.47 * n, 4.35)) & (val.max(axis=1) > 1.35))[0]
    if not len(sel):
        return
    p, u, v, w = [z[sel] for z in (p, u, v, w)]
    # refine linear time vs cycle with two independent phase origins
    for iteration in range(3):
        Y = x[None, :] - u[:, None]
        D = ph(Y, p[:, None])
        E = ph(Y - v[:, None], p[:, None])
        M = np.minimum(abs(D), abs(E)) < w[:, None] * [2.65, 2.2, 1.95][iteration]
        B = M & (abs(D) > abs(E))
        R = M & ~B
        na = R.sum(axis=1)
        nb = B.sum(axis=1)
        cycles = np.rint((Y - v[:, None] * B) / p[:, None])

        def means(mask, z):
            return (mask * z).sum(axis=1) / np.maximum(mask.sum(axis=1), 1)

        ca, cb = means(R, cycles), means(B, cycles)
        C = (cycles - ca[:, None]) * R + (cycles - cb[:, None]) * B
        slope = (C * Y).sum(axis=1) / np.maximum((C * C).sum(axis=1), 1)
        p = np.where(abs(slope - p) < 0.02, slope, p)
        step = means(R, Y) - p * ca
        v = means(B, Y) - p * cb - step
        u = u + step
    keep = (
        (na >= 3)
        & (nb >= 2)
        & (na + nb >= max(6, 0.65 * n))
        & (abs(v) / p > 0.135)
        & (abs(v) / p < 0.47)
    )
    if not keep.any():
        return
    ii = np.flatnonzero(keep)
    ii = ii[np.argsort(-(na + nb)[ii])]
    ii = ii[np.sort(np.unique(np.round(1 / p[ii], 5), return_index=True)[1])][:14]
    p, u, v, w = [z[ii] for z in (p, u, v, w)]
    # Score each proposed period on all measurements. Count deep visits and penalize missing eclipses.
    Y = t[None, :] - u[:, None]
    D = abs(ph(Y, p[:, None]))
    E = abs(ph(Y - v[:, None], p[:, None]))
    good = (y > 0.055) & (y / e > 2.7)
    best = None
    for scale in [0.62, 1.1, 1.7]:
        W = w[:, None] * scale
        near = np.minimum(D, E) < W
        hits = (near & good).sum(axis=1)
        missed = (near & (~good)).sum(axis=1)
        support = ((np.minimum(D, E) < W * 1.8) & ok).sum(axis=1)
        q = hits - 1.6 * missed + support * 0.48 - 0.35 * (ok.sum() - support)
        q[
            (np.sum((D < W) & good, axis=1) < 3) | (np.sum((E < W) & good, axis=1) < 2)
        ] = -1000
        i = np.argmax(q)
        if q[i] > 3 and (best is None or q[i] > best[0]):
            best = [
                q[i],
                p[i],
                u[i],
                v[i],
                w[i] * scale,
                hits[i],
                missed[i],
                support[i],
                ok.sum(),
                nn,
            ]
    return best


def run(f):
    tag = Path(f).stem[5:]
    dest = Path("search" + tag + ".csv")
    if dest.exists():
        return
    tt = time.time()
    a = np.load(f)
    rows = []
    for rid in a.files:
        result = search(a[rid])
        if result:
            rows.append([rid] + result)
    b = pd.DataFrame(
        rows, columns="rid q period ep off w nhit miss aligned strong nights".split()
    )
    b["rid"] = b.rid.astype("int64")
    b = b.merge(pd.read_csv("pool" + tag + ".csv"), on="rid")
    b.sort_values("q", ascending=False).to_csv(dest, index=False)
    print(tag, len(a.files), len(b), round(time.time() - tt, 1))


if __name__ == "__main__":
    for f in sorted(glob.glob("light*.npz")):
        if Path(f.replace("light", "pool").replace(".npz", ".csv")).exists():
            run(f)
