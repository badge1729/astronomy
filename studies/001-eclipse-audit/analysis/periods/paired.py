from pathlib import Path

import numpy as np
import pandas as pd
from adjudicate import corr
from blind import folded, weight
from scipy.optimize import least_squares
from scipy.signal import find_peaks


def ph(d, p):
    return d - p * np.rint(d / p)


def curve(t, x):
    p, e, o, wa, wb, ha, hb, c = x
    return (
        c
        + ha * np.maximum(0, 1 - (ph(t - e, p) / wa) ** 2) ** 1.4
        + hb * np.maximum(0, 1 - (ph(t - e - o, p) / wb) ** 2) ** 1.4
    )


def fitpair(A, p):
    t, y, e, band, _, org = A.T
    y = np.clip(org, -0.25, 2.1)
    m = folded(t, y, weight(e), 1 / p, n=160, s=1.4)
    peaks, _ = find_peaks(np.tile(m, 3), distance=23, prominence=0.08 * np.ptp(m))
    peaks = peaks[(peaks >= 160) & (peaks < 320)] - 160
    peaks = peaks[np.argsort(-m[peaks])]
    if len(peaks) < 2:
        return

    def width(j):
        span = 1
        while (
            span < 28
            and np.mean([m[(j - span) % 160], m[(j + span) % 160]]) > m[j] * 0.58
        ):
            span += 1
        return np.clip(1.7 * p * span / 160, 0.02, 0.169 * p)

    j, h = peaks[:2]
    ep = 59000 + p * j / 160
    off = ph((h - j) * p / 160, p)
    dt = 0.055 * p
    dp = 0.09 * p / np.ptp(t)
    x0 = [
        p,
        ep,
        off,
        width(j),
        width(h),
        np.clip(m[j], 0.02, 2.0),
        np.clip(m[h], 0.02, 2.0),
        0.0,
    ]
    res = least_squares(
        lambda v: (curve(t, v) - y) / np.hypot(e, 0.01),
        x0,
        bounds=(
            [p - dp, ep - dt, off - dt, 0.009, 0.009, 0.01, 0.01, -0.2],
            [p + dp, ep + dt, off + dt, 0.18 * p, 0.18 * p, 2.5, 2.5, 0.2],
        ),
        loss="soft_l1",
        f_scale=1.9,
        x_scale="jac",
        max_nfev=130,
        xtol=1e-12,
    )
    x = res.x
    u = np.sqrt(np.maximum(0, np.diag(np.linalg.pinv(res.jac.T @ res.jac))))
    return x, u


def run():
    d = pd.read_csv("leads.csv", dtype={"TIC": str})
    gg = pd.read_csv("visits.csv")
    rows = []
    for r in d[d.two_dips].itertuples():
        A = np.load(f"phot/z{r.seq}.npy")
        ans = fitpair(A, r.refined_fold)
        if ans is None:
            continue
        x, u = ans
        p, ep, o, wa, wb, ha, hb, c = x
        q = gg[gg.seq == r.seq]
        gt = curve(q.t.values, x)
        row = dict(
            seq=r.seq,
            TIC=r.TIC,
            source_id=r.source_id,
            ra=r.ra,
            dec=r.dec,
            P_Gaia=r.gaia_period,
            P_ZTF=p,
            formal_error=u[0],
            epoch=ep + 2400000.5,
            offset=o,
            phase=o / p % 1,
            depthA=ha,
            depthB=hb,
            wa=wa,
            wb=wb,
            c=c,
            gaia_model_r=corr(q.dm.values, gt),
            gaia_in=sum(gt - c > 0.04),
            gaia_hit=sum((q.dm > 0.04) & (gt - c > 0.04)),
            gaia_miss=sum((q.dm > 0.08) & (gt - c < 0.005)),
        )
        for tag in ["z", "t", "b"]:
            f = Path(f"phot/{tag}{r.seq}.npy")
            if not f.exists():
                continue
            t, y = np.load(f)[:, :2].T
            row[tag + "corr"] = corr(curve(t, x), y)
            for ab, off, w in [("A", 0, wa), ("B", o, wb)]:
                dt = t - ep - off
                use = abs(ph(dt, p)) < 0.57 * w
                base = abs(ph(dt, p)) > 1.35 * w
                base &= abs(ph(dt, p)) < min(2.8 * w, p * 0.20)
                if not use.any():
                    continue
                row[tag + ab + "n"] = int(use.sum())
                row[tag + ab + "cycles"] = len(np.unique(np.rint(dt[use] / p)))
                row[tag + ab + "dip"] = (
                    np.median(y[use]) - np.median(y[base]) if base.any() else np.nan
                )
        rows.append(row)
    out = pd.DataFrame(rows)
    out["checked"] = (
        out.zAcycles.ge(3)
        & out.zBcycles.ge(3)
        & (out.zAdip > 0.04)
        & (out.zBdip > 0.04)
        & (out.tAdip > 0)
        & (out.tBdip > 0)
        & (out.bAdip > 0)
        & (out.bBdip > 0)
        & (out.tcorr > 0.25)
        & (out.bcorr > 0.25)
        & (out.gaia_model_r > 0.6)
        & (out.gaia_hit >= 2)
        & (out.gaia_miss <= 1)
        & (out.seq.isin(d[d.replicated.eq(True) & (d.peak_sep_pixels < 1.5)].seq))
    )
    out.to_csv("pairfits.csv", index=False)
    print(
        out[
            [
                "seq",
                "TIC",
                "P_Gaia",
                "P_ZTF",
                "phase",
                "depthA",
                "depthB",
                "zAcycles",
                "zBcycles",
                "gaia_model_r",
                "gaia_hit",
                "gaia_miss",
                "tcorr",
                "bcorr",
                "checked",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
