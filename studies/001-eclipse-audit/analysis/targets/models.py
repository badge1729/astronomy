"""Robust ZTF profiles, TESS timing regression and the joint 19-day fit."""

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

trial = {"north": (7.2857, 59502.511, 3.06), "south": (21.2535, 59202.37, -5.705)}


def phase(t, p):
    return (t + 0.5 * p) % p - 0.5 * p


def shape(t, w):
    return np.maximum(0.0, 1 - (t / w) ** 2) ** 1.4


def model(t, x):
    p, ep, off, w1, w2, h1, h2 = x
    return h1 * shape(phase(t - ep, p), w1) + h2 * shape(phase(t - ep - off, p), w2)


def zfit(key, z, wt=None):
    p, e, o = trial[key]
    x0 = [p, e, o, 0.12, 0.11, 0.23, 0.17]
    h = z.t.values
    y = z.dm.values
    err = np.hypot(z.magerr.values, 0.015)
    if wt is not None:
        err = err / np.sqrt(np.maximum(wt, 1.0e-10))
    opt = least_squares(
        lambda x: (model(h, x) - y) / err,
        x0,
        bounds=(
            [p - 0.002, e - 0.1, o - 0.14, 0.03, 0.03, 0.03, 0.03],
            [p + 0.002, e + 0.1, o + 0.14, 0.27, 0.27, 0.75, 0.75],
        ),
        loss="soft_l1",
        f_scale=1.5,
        xtol=2e-13,
        ftol=2e-12,
        x_scale="jac",
    )
    return opt.x, np.sqrt(np.diag(np.linalg.pinv(opt.jac.T @ opt.jac)))


def clean(d):
    ok = np.ones(len(d), bool)
    t = d.t.values
    for a in np.flatnonzero(np.diff(t) > 0.05):
        ok &= (t < t[a] - 0.20) | (t > t[a + 1] + 0.20)
    return d[ok & (t > t[0] + 0.2) & (t < t[-1] - 0.2)].copy()


def events(key, x, col="y"):
    rows = []
    p, ep, off, *_ = x
    for s, a in pd.read_csv(key + "space.csv").groupby("sector"):
        b = clean(a)
        for j, h in enumerate([0, off]):
            base = ep + h
            for n in np.unique(np.rint((b.t - base) / p)).astype(int):
                tc = base + n * p
                dt = b.t.values - tc
                w = x[3 + j]
                use = abs(dt) < 0.24
                if sum(abs(dt) < 0.06) < 3:
                    continue
                tt = dt[use]
                yy = b[col].values[use]
                sig = 1.4826 * np.median(abs(b[col] - np.median(b[col])))

                def cost(v):
                    t0, width, amp, c, slope = v
                    return (yy - c - slope * tt + amp * shape(tt - t0, width)) / sig

                opt = least_squares(
                    cost,
                    [0, w, 7, 0, 0],
                    loss="soft_l1",
                    f_scale=1.75,
                    bounds=([-0.07, 0.04, 0.1, -12, -50], [0.07, 0.19, 25, 12, 50]),
                )
                et = np.sqrt(np.linalg.pinv(opt.jac.T @ opt.jac)[0, 0])
                t0, width, amp, c, slope = opt.x
                rows.append(
                    [
                        s,
                        "AB"[j],
                        n,
                        tc,
                        len(tt),
                        t0 * 1440,
                        tc + t0,
                        et * 1440,
                        width,
                        amp,
                        sig,
                        float(np.std(cost(opt.x))),
                    ]
                )
    return pd.DataFrame(
        rows,
        columns="sector eclipse cycle calc N offset_min center err_min hw depth sig scatter".split(),
    )


def independent(e):
    # Independent timing regression on TESS centers. Cycle labels assigned from ZTF.
    a = e[e.err_min < 24].copy()
    M = np.array([np.ones(len(a)), a.cycle, (a.eclipse == "B").astype(int)]).T
    w = 1 / (np.maximum(a.err_min.values, 2) / 1440) ** 2
    cov = np.linalg.inv(M.T @ (w[:, None] * M))
    best = cov @ (M.T @ (w * a.center.values))
    oc = (a.center - M @ best) * 1440
    return best, np.sqrt(cov.diagonal()), oc


def initial():
    return np.array([19.00520, 59217.304, -7.746, 0.125, 0.096, 0.271, 0.319, 1.7, 2.0])


def setup(b, extension="none"):
    t = b.t.values
    y = b.y.values
    err = b.s.values
    n = b.n.values
    sec = (b.ecl == "B").values
    kind = (b.key == "TESS").values
    best = initial()
    if extension != "none":
        best = np.r_[best, 0.0]

    def predicted(xx):
        p, e, off, w1, w2, h1, h2, t1, t2 = xx[:9]
        timing = n * p + e + np.where(sec, off, 0.0)
        if extension == "quad":
            timing += xx[9] * (n * 0.01) ** 2
        if extension == "split":
            timing += xx[9] * n * 0.01 * sec
        width = np.where(sec, w2, w1)
        return np.where(kind, np.where(sec, t2, t1), np.where(sec, h2, h1)) * shape(
            t - timing, width
        )

    def residual(xx):
        return (y - predicted(xx)) / err

    def fitmodel(wg=None, st=None):
        wt = 1 if wg is None else np.sqrt(wg)
        start = best if st is None else st

        def cost(z):
            delta = residual(z)
            return wt * delta / np.sqrt(0.5 * (1 + np.sqrt(1 + (delta / 2.0) ** 2)))

        free = np.ones(len(start), dtype=bool)
        if not kind.any():
            free[7:9] = False
        if kind.all():
            free[5:7] = False
        if not sec.any():
            free[[2, 4, 6, 8]] = False
        if sec.all():
            free[[1, 3, 5, 7]] = False

        def expand(z):
            v = start.copy()
            v[free] = z
            return v

        solution = least_squares(
            lambda z: cost(expand(z)),
            start[free],
            x_scale="jac",
            ftol=1.0e-11,
            xtol=2.0e-13,
            max_nfev=65,
        )
        solution.x = expand(solution.x)
        return solution

    return fitmodel, predicted, residual


def min_e(ph):
    return brentq(
        lambda e: (np.arcsin(e) + e * np.sqrt(1 - e**2)) / np.pi + 0.5 - ph, 0, 0.9999
    )


def jack(df, extension="none", verbose=True):
    fitmodel, predicted, residual = setup(df, extension)
    res = fitmodel()
    vals = res.x
    ids = df.block.unique()
    jj = []
    for g in ids:
        w = (df.block != g).values
        par = fitmodel(w, vals).x
        jj.append(par)
    annual = np.array(jj)
    err = annual.std(axis=0) * np.sqrt(len(ids) - 1)
    if verbose:
        print(extension, len(ids), len(df), "cost", round(res.cost * 2, 3))
        print("best", vals.round(7))
        print("jack", err.round(7))
        print("min/max p", annual[:, 0].min(), annual[:, 0].max())
        print("phase", 1 + vals[2] / vals[0], min_e(1 + vals[2] / vals[0]))
        if extension != "none":
            print("min max ext", annual[:, -1].min(), annual[:, -1].max())
    return vals, err, annual, res.cost * 2
