import glob
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares
from seek import ph


def shape(y, w):
    return np.maximum(1 - (y / w) ** 2, 0) ** 1.4


def mod(t, x):
    p, ep, o, w, v, h, j = x
    return h * shape(ph(t - ep, p), w) + j * shape(ph(t - ep - o, p), v)


def edge(phase):
    return brentq(
        lambda e: np.arcsin(e) + e * np.sqrt(1 - e * e) - np.pi * abs(phase - 0.5),
        0,
        0.9999999,
    )


def solve(A, p, ep, o, w0, x0=None, fixed=False):
    t, y, err, b = A.T
    t0 = ep + p * np.round((np.mean(t) - ep) / p)
    err = np.hypot(err, 0.010)
    w = np.clip(w0 * 1.6, 0.075, 0.24)

    def amp(d):
        m = y[abs(d) < w * 0.68]
        return np.clip(np.quantile(m, 0.72) if len(m) else 0.15, 0.08, 1.4)

    v0 = [p, t0, o, w, w, amp(ph(t - t0, p)), amp(ph(t - t0 - o, p))]
    dt = 0.21
    dp = 0.22 * p / np.ptp(t)
    if x0 is not None:
        v0 = list(x0)
        v0[1] = t0
        dt = 0.07
        dp = 0.10 * p / np.ptp(t)
    if fixed:
        dp = 0.00000001
    q = least_squares(
        lambda x: (mod(t, x) - y) / err,
        v0,
        loss="soft_l1",
        f_scale=2.1,
        x_scale="jac",
        bounds=(
            [p - dp, t0 - dt, o - dt, 0.025, 0.025, 0.02, 0.02],
            [p + dp, t0 + dt, o + dt, 0.45, 0.45, 2.8, 2.8],
        ),
        xtol=1.0e-11,
        ftol=1.0e-8,
        max_nfev=55,
    )
    x = q.x
    unc = np.sqrt(np.maximum(0, np.diag(np.linalg.pinv(q.jac.T @ q.jac))))
    return x, unc


def stats(A, x):
    t, y, e, b = A.T
    p, ep, o, w, v, h, j = x
    d = ph(t - ep, p)
    s = ph(t - ep - o, p)
    pred = mod(t, x)
    z = np.maximum(0.055, 2.8 * e)
    hit = y > z
    near = np.minimum(abs(d / w), abs(s / v)) < 1.15
    strong = (y > 0.105) & (y / e > 4)
    unexpl = strong & ~near
    values = []
    for dt, width, depth in [(d, w, h), (s, v, j)]:
        win = abs(dt) < 0.68 * width
        ok = win & hit
        values += [
            np.unique(np.round((t[ok] - dt[ok]) / p)).size,
            int(ok.sum()),
            int((win & ~hit).sum()),
            len(np.unique(b[ok])),
            round(np.median(y[win]), 5) if win.any() else 0,
        ]
    phase = (o / p) % 1
    red = np.minimum((y / e) ** 2, 100).sum()
    fit = np.minimum(((y - pred) / e) ** 2, 100).sum()
    return [
        phase,
        abs(phase - 0.5),
        edge(phase),
        *values,
        int(strong.sum()),
        int(unexpl.sum()),
        np.sum(np.maximum(y[unexpl] - 0.05, 0))
        / max(0.01, np.sum(np.maximum(y[strong] - 0.05, 0))),
        (red - fit) / max(1, red - len(t)),
        (red - fit),
        len(t),
    ]


cols = "P epoch off wa wb ha hb Perr Terr Oerr wb1err wb2err d1err d2err phase shift emin na ca missA ba medA nb cb missB bb medB strong stray frac improvement gain N".split()


def one(f):
    tag = Path(f).stem[6:]
    out = Path("results" + tag + ".csv")
    if out.exists():
        return
    z = np.load("light" + tag + ".npz")
    rows = []
    for row in pd.read_csv(f).itertuples():
        a = z[str(row.rid)]
        x, u = solve(a, row.period, row.ep, row.off, row.w)
        rows.append(
            [row.rid, row.ra, row.dec, row.r, row.g, row.q, *x, *u, *stats(a, x)]
        )
    df = pd.DataFrame(rows, columns=["rid", "ra", "dec", "r", "g", "q"] + cols)
    df.to_csv(out, index=False)


def allresults():
    df = pd.concat(
        [pd.read_csv(f) for f in glob.glob("results*csv")], ignore_index=True
    )
    df["region"] = df.rid.astype(str).str[:3]
    df["keep"] = (
        (df.na >= 3)
        & (df.nb >= 3)
        & (df.ca >= 4)
        & (df.cb >= 4)
        & (df.ba == 2)
        & (df.bb == 2)
        & (df.missA <= df.ca * 0.33)
        & (df.missB <= df.cb * 0.33)
        & (df.frac < 0.16)
        & (df["shift"].between(0.05, 0.35))
        & (df.ha >= 0.08)
        & (df.hb >= 0.08)
        & (df.wa < 0.09 * df.P)
        & (df.wb < 0.09 * df.P)
        & (df.gain > 220)
        & (df.P.between(4, 35))
    )
    df = df.sort_values(["keep", "gain"], ascending=False)
    df.to_csv("screen.csv", index=False)
    return df


def show():
    df = allresults()
    print(df.groupby("region").keep.agg(["size", "sum"]))
    print(
        df[(df.keep) | (df.rid.isin([514204200009363, 514204400019045]))][
            [
                "rid",
                "keep",
                "P",
                "phase",
                "wa",
                "wb",
                "ha",
                "hb",
                "na",
                "nb",
                "missA",
                "missB",
                "stray",
                "frac",
                "improvement",
            ]
        ]
        .round(4)
        .to_string(index=False)[:2700]
    )


if __name__ == "__main__":
    for f in glob.glob("search*csv"):
        one(f)
    show()
