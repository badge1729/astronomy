"""Recompute the 13 Gaia fields, ZTF screen and phase tests for the 22 systems."""

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from refine import mod, solve, stats
from scipy.spatial import cKDTree
from scipy.stats import binomtest
from score import ttest
from seek import ph


def ratio(y0, n0, y, n):
    if y + y0 == 0:
        return [np.nan] * 4
    test = binomtest(int(y0), int(y + y0), n0 / (n0 + n), alternative="greater")
    l, u = binomtest(int(y0), int(y + y0)).proportion_ci(0.95)
    return [
        (y0 * n / (y * n0)) if y else np.inf,
        l / (1 - l) * n / n0,
        u / (1 - u) * n / n0 if u < 1 else np.inf,
        test.pvalue,
    ]


def verify():
    pool = pd.concat([pd.read_csv(f) for f in glob.glob("pool*.csv")])
    if not (len(pool) == pool.rid.nunique() == pool.gid.nunique() == 199911):
        raise ValueError(
            "Check failed: len(pool)==pool.rid.nunique()==pool.gid.nunique()==199911"
        )
    if not (
        not cKDTree(np.stack([pool.ra * 0.98, pool.dec], axis=1)).query_pairs(
            0.85 / 3600
        )
    ):
        raise ValueError(
            "Check failed: not cKDTree(np.stack([pool.ra*.98,pool.dec],axis=1)).query_pairs(.85/3600)"
        )
    z = pd.read_csv("screen.csv")
    keep = (
        (z.na >= 3)
        & (z.nb >= 3)
        & (z.ca >= 4)
        & (z.cb >= 4)
        & (z.ba == 2)
        & (z.bb == 2)
        & (z.missA <= z.ca * 0.33)
        & (z.missB <= z.cb * 0.33)
        & (z.frac <= 0.06)
        & (z["shift"].between(0.05, 0.35))
        & (z.ha >= 0.08)
        & (z.hb >= 0.08)
        & (z.wa < 0.09 * z.P)
        & (z.wb < 0.09 * z.P)
        & (z.gain > 220)
        & (z.P.between(4, 35))
    )
    if not ((keep == (z.keep & (z.frac <= 0.06))).all()):
        raise ValueError("Check failed: (keep==(z.keep&(z.frac<=.06))).all()")
    main = set(z.rid[keep])
    d = pd.read_csv("confirmed.csv", dtype={"sectors": str})
    if not (
        d.source_id.nunique() == d.TIC.nunique() == len(d) == 22
        and (d.prior != "ECL").sum() == 7
    ):
        raise ValueError(
            "Check failed: d.source_id.nunique()==d.TIC.nunique()==len(d)==22 and (d.prior!='ECL').sum()==7"
        )
    if not (
        main
        == set(d.rid[d.status.isin(["uniform", "longer orbit"])])
        | {514204200009363, 514204400019045, 513214200010940}
    ):
        raise ValueError(
            "Check failed: main==set(d.rid[d.status.isin(['uniform','longer orbit'])])|{514204200009363,514204400019045,513214200010940}"
        )
    inj = pd.read_csv("simulations.csv")
    ns = []
    cs = []
    for f in [514, 513, 461]:
        n = (pool.rid // 10**12 == f).sum()
        k = sum(1 for x in main if x // 10**12 == f)
        sim = inj.query("field==@f")
        print("ZTF", f, k, n, sim.accepted.sum(), len(sim))
        ns.append(n)
        cs.append(k)
    if not (ns == [101750, 49849, 48312] and cs == [6, 9, 6]):
        raise ValueError("Check failed: ns==[101750,49849,48312] and cs==[6,9,6]")
    if not (
        len(inj) == 2304
        and inj.accepted.sum() == 776
        and inj[inj.field == 514].accepted.sum() == 382
    ):
        raise ValueError(
            "Check failed: len(inj)==2304 and inj.accepted.sum()==776 and inj[inj.field==514].accepted.sum()==382"
        )
    print(
        "ZTF ratio, interval and upper-tail test",
        np.round(ratio(6, ns[0], 15, sum(ns[1:])), 5),
    )
    print("After period review", np.round(ratio(5, ns[0], 14, sum(ns[1:])), 5))
    gr = []
    for k in pd.read_csv("regions.csv").k:
        g = pd.read_csv(f"gaia{k}.csv" if k else "test.csv")
        n = pd.read_csv(f"denom{k}.csv" if k else "density.csv").n[0]
        shift = abs(
            (abs(g.derived_primary_ecl_phase - g.derived_secondary_ecl_phase) % 1) - 0.5
        )
        use = (
            g.phot_g_mean_mag.between(14, 19.5)
            & (1 / g.frequency).between(4, 35)
            & shift.between(0.05, 0.35)
            & (g.derived_primary_ecl_depth >= 0.08)
            & (g.derived_secondary_ecl_depth >= 0.08)
            & (g.derived_primary_ecl_duration <= 0.18)
            & (g.derived_secondary_ecl_duration <= 0.18)
        )
        gr.append([use.sum(), n])
    if not (
        gr[0] == [3, 190751] and np.array_equal(np.sum(gr[1:], axis=0), [57, 2173552])
    ):
        raise ValueError(
            "Check failed: gr[0]==[3,190751] and np.array_equal(np.sum(gr[1:],axis=0),[57,2173552])"
        )
    print(
        "Gaia ratio, interval and upper-tail test",
        np.round(ratio(*gr[0], *np.sum(gr[1:], axis=0)), 5),
    )
    a = pd.read_csv("alerts.csv")
    ev = pd.read_csv("events.csv")
    if not (len(ev) == 259 and (ev.median_drop > 0).all()):
        raise ValueError("Check failed: len(ev)==259 and (ev.median_drop>0).all()")
    j = pd.read_csv("alias.csv")
    if not (
        len(j) == 10
        and j.loc[j.half_cycle % 2 == 0, "drop"].min() > 8
        and j.loc[j.half_cycle % 2 == 1, "drop"].abs().max() < 1
    ):
        raise ValueError(
            "Check failed: len(j)==10 and j.loc[j.half_cycle%2==0,'drop'].min()>8 and j.loc[j.half_cycle%2==1,'drop'].abs().max()<1"
        )
    ct = np.zeros(8, dtype=int)
    for r in d.itertuples():
        x = [r.P, r.epoch, r.off, r.wa, r.wb, r.ha, r.hb]
        A = np.load(f"z{r.rid}.npy", allow_pickle=False)
        if not (len(A) == r.N):
            raise ValueError("Check failed: len(A)==r.N")
        fit, u = solve(A, r.P, r.epoch, r.off, 0.09, x0=x)
        if not (abs(fit[0] - r.P) < max(0.000003, 2 * r.Perr)):
            raise ValueError("Check failed: abs(fit[0]-r.P)<max(.000003,2*r.Perr)")
        if not (min(stats(A, x)[3], stats(A, x)[8]) >= 3):
            raise ValueError("Check failed: min(stats(A,x)[3],stats(A,x)[8])>=3")
        peaks = pd.read_csv(f"bls{r.rid}.csv")
        if not (abs(peaks.P.iloc[r.bls_rank - 1] / r.P - 1) < 0.001):
            raise ValueError("Check failed: abs(peaks.P.iloc[r.bls_rank-1]/r.P-1)<.001")
        g = pd.read_csv(f"v{r.rid}.csv")
        p = mod(g.t.values, x)
        if not (
            len(g) == r.gN
            and (p > 0.04).sum() == r.gIn
            and sum((p > 0.04) & (g.dm > 0.04)) == r.gHit
        ):
            raise ValueError(
                "Check failed: len(g)==r.gN and (p>.04).sum()==r.gIn and sum((p>.04)&(g.dm>.04))==r.gHit"
            )
        if not (not any((p == 0) & (g.dm > 0.08))):
            raise ValueError("Check failed: not any((p==0)&(g.dm>.08))")
        q = a[a.rid == r.rid]
        inside = (
            np.minimum(
                abs(ph(q.t - r.epoch, r.P) / r.wa),
                abs(ph(q.t - r.epoch - r.off, r.P) / r.wb),
            )
            < 1
        )
        if not ((q.inside == inside).all()):
            raise ValueError("Check failed: (q.inside==inside).all()")
        if not ((q.late == (q.t > A[:, 0].max() + 0.1)).all()):
            raise ValueError("Check failed: (q.late==(q.t>A[:,0].max()+.1)).all()")
        quality = pd.read_csv("quality.csv")
        t = pd.concat(
            [
                pd.read_csv(f"space{k}_{r.rid}.csv")
                for k in sorted(quality[(quality.rid == r.rid) & quality.use].sector)
            ],
            ignore_index=True,
        )
        reg = ttest(t, x, "y")
        simple = ttest(t, x, "simple")
        if not (
            reg[1::2] == [r.rankA, r.rankB, r.rankAB]
            and simple[1::2] == [r.simpleRankA, r.simpleRankB, r.simpleRankAB]
        ):
            raise ValueError(
                "Check failed: reg[1::2]==[r.rankA,r.rankB,r.rankAB] and simple[1::2]==[r.simpleRankA,r.simpleRankB,r.simpleRankAB]"
            )
        if not (max(reg[1], reg[3]) <= 600 and max(reg[5], simple[5]) <= 90):
            raise ValueError(
                "Check failed: max(reg[1],reg[3])<=600 and max(reg[5],simple[5])<=90"
            )
        for v in ev.query("tic==@r.TIC").itertuples():
            frame = t[t.sector == v.sector]
            w = r.wa if v.ab == "A" else r.wb
            tc = r.epoch + v.cycle * r.P + (0 if v.ab == "A" else r.off)
            dt = abs(frame.t - tc)
            outer = (dt > 1.15 * w) & (dt < 2.5 * w)
            if not (
                (dt < 0.6 * w).sum() == v.points
                and np.isclose(
                    np.median(frame.y[outer]) - np.median(frame.y[dt < 0.6 * w]),
                    v.median_drop,
                )
            ):
                raise ValueError(
                    "Check failed: (dt<.6*w).sum()==v.points and np.isclose(np.median(frame.y[outer])-np.median(frame.y[dt<.6*w]),v.median_drop)"
                )
        ct += [
            len(A),
            len(g),
            int(r.gHit),
            len(q),
            inside.sum(),
            sum(inside & q.late),
            sum(q.late),
            r.evtA + r.evtB,
        ]
    print(
        "ZTF points, Gaia visits and hits, alerts, matches, later matches and total later, TESS windows",
        ct,
    )
    if not (ct.tolist() == [28711, 1485, 72, 753, 738, 173, 179, 259]):
        raise ValueError(
            "Check failed: ct.tolist()==[28711,1485,72,753,738,173,179,259]"
        )
    s = pd.read_csv("spacefit.csv")
    if not (len(s) == 21 and (abs(s.P_tess / s.P_ztf - 1) < 0.000014).all()):
        raise ValueError(
            "Check failed: len(s)==21 and (abs(s.P_tess/s.P_ztf-1)<.000014).all()"
        )
    v = pd.read_csv("midpoints.csv").query("tic==291298372 and ab=='B'").midpoint_hmjd
    if not (abs(np.ptp(v.values) - 16.967218) < 0.0001):
        raise ValueError("Check failed: abs(np.ptp(v.values)-16.967218)<.0001")
    public = pd.read_csv(Path(sys.argv[1]) / "catalog/field.csv")
    if not (set(public.TIC) == set(d.TIC)):
        raise ValueError("Check failed: set(public.TIC)==set(d.TIC)")
    if not (
        np.allclose(public.set_index("TIC").loc[d.TIC].ZTF_P_d, d.P, rtol=0, atol=1e-9)
    ):
        raise ValueError(
            "Check failed: np.allclose(public.set_index('TIC').loc[d.TIC].ZTF_P_d,d.P,rtol=0,atol=1e-9)"
        )
    print("Field comparison | 22 systems and both population comparisons reproduced.")


if __name__ == "__main__":
    verify()
