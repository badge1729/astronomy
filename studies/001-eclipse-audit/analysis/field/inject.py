import glob
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from refine import mod, solve, stats
from seek import search

duckdb.sql("set threads=2")


def simulate(tag):
    from re import fullmatch

    if not fullmatch(r"(?:514|513|461)_c[0-9]{2}_q[1-4]", tag):
        raise ValueError("Unexpected detector")
    path = Path("injection" + tag + ".csv")
    if path.exists():
        return
    fg = tag[:3]
    fi = tag[4:]
    rng = np.random.default_rng(9321 + int(tag[:3] + tag[-4:-2] + tag[-1]))
    pool = pd.read_csv("pool" + tag + ".csv")
    pool = pool[(pool.nd < 3) & ~pool.sel]
    ix = np.concatenate(
        [
            rng.choice(np.where(q)[0], 18, replace=False)
            for q in [pool.r < 17, pool.r >= 17]
        ]
    )
    stars = pool.iloc[ix]
    look = {}
    for b in "rg":
        fn = f"ztf_000{fg}_z{b}_{fi}_dr24.parquet"
        if fg == "514":
            fn = "../" + fn
        ids = ",".join(stars[b + "id"].map(int).astype(str))
        rows = duckdb.sql(
            f"select objectid,hmjd,mag,magerr,catflags from '{fn}' where objectid in ({ids})"
        ).fetchall()
        for i, t, m, e, c in rows:
            v = np.stack([t, m, e, c], axis=1)
            v = v[(v[:, 3] == 0) & (v[:, 2] > 0.001) & (v[:, 2] < 0.12)]
            v[:, 1] -= np.median(v[:, 1])
            v[:, 2] = np.maximum(v[:, 2], max(0.010, np.median(abs(v[:, 1])) * 1.25))
            v[:, 3] = int(b == "g")
            look[i] = v
    records = []
    for star in stars.itertuples():
        f = np.vstack([look[star.rid], look[star.gid]])
        f = f[np.argsort(f[:, 0])]
        for k, (p0, phase, w, v, h, j) in enumerate(
            [
                (7.2857, 0.420, 0.100, 0.098, 0.193, 0.107),
                (19.005, 0.592, 0.111, 0.078, 0.276, 0.326),
                (21.253, 0.731, 0.095, 0.148, 0.402, 0.233),
                (10.81, 0.323, 0.107, 0.219, 0.459, 0.219),
            ]
        ):
            p = p0
            ep = 59000 + rng.uniform(0, p)
            x = [p, ep, p * phase, w, v, h, j]
            A = f.copy()
            A[:, 1] += mod(A[:, 0], x)
            t, y, e, b = A.T
            sig = y / e
            hit = (y >= 0.1) & (sig >= 4)
            n = hit.sum()
            found = False
            match = False
            accepted = False
            if (
                n >= 6
                and n < 0.14 * len(t)
                and len(np.unique(b[hit])) == 2
                and np.sum((y < -0.10) & (sig < -4)) <= max(2, 0.42 * n)
                and np.unique(t[hit].astype(int)).size >= 5
            ):
                z = search(A)
                if z:
                    found = True
                    q, P, ep2, o, w2 = z[:5]
                    if abs(P / p - 1) < 0.001:
                        xx, u = solve(A, P, ep2, o, w2)
                        (
                            a,
                            sh,
                            emin,
                            na,
                            ca,
                            ma,
                            ba,
                            m1,
                            nb,
                            cb,
                            mb,
                            bb,
                            m2,
                            tot,
                            stray,
                            frac,
                            imp,
                            gain,
                            N,
                        ) = stats(A, xx)
                        match = (
                            abs(xx[0] / p - 1) < 0.0003
                            and abs(sh - abs(phase - 0.5)) < 0.02
                        )
                        accepted = bool(
                            match
                            and na >= 3
                            and nb >= 3
                            and ca >= 4
                            and cb >= 4
                            and ba == bb == 2
                            and ma <= ca * 0.33
                            and mb <= cb * 0.33
                            and frac <= 0.06
                            and 0.05 <= sh <= 0.35
                            and min(xx[5:]) >= 0.08
                            and max(xx[3:5]) < 0.09 * xx[0]
                            and gain > 220
                            and 4 <= xx[0] <= 35
                        )
            records.append(
                [fg, tag, star.rid, star.r, k, p, ep, n, found, match, accepted]
            )
    tab = pd.DataFrame(
        records,
        columns="field quad rid r template p epoch hits proposal matched accepted".split(),
    )
    tab.to_csv(path, index=False)
    print(tag, tab.accepted.sum(), flush=True)


if __name__ == "__main__":
    for fn in sorted(glob.glob("pool*.csv")):
        simulate(Path(fn).stem[4:])
