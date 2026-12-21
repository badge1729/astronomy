import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares


def run():
    r = pd.read_csv("pairfits.csv").query("seq==413").iloc[0]
    print(r.TIC, r.P_ZTF)
    sets = []
    rows = []
    for lab in "tb":
        p = Path(f"phot/{lab}413.npy")
        t, y, raw = np.load(p).T
        sector = json.loads(
            Path("blindt/413.json" if lab == "t" else "second/413.json").read_text()
        )["sector"]
        sets.append(pd.DataFrame(dict(sec=sector, t=t, dm=y)))
    for sec in (87, 111):
        v = pd.read_csv(f"deep/235443083_{sec}_lc.csv")
        sets.append(pd.DataFrame(dict(sec=sec, t=v.t, dm=-v.y)))
    allobs = pd.concat(sets, ignore_index=True)
    allobs.to_csv("TIC235443083-tess.csv", index=False)
    for sec, v in allobs.groupby("sec"):
        t = v.t.values
        dm = v.dm.values
        sig = 1.4826 * np.median(abs(dm - np.median(dm)))
        print(sec, len(v), sig)
        for ab, off, w in [("A", 0, r.wa), ("B", r.offset, r.wb)]:
            u = t - r.epoch + 2400000.5 - off
            for z in np.unique(np.rint(u / r.P_ZTF)):
                delta = u - z * r.P_ZTF
                in0 = abs(delta) < 0.6 * w
                fl = abs(delta) < 2.5 * w
                if sum(in0) < 3 or not (
                    sum(fl & (delta < -0.95 * w)) >= 2
                    and sum(fl & (delta > 0.95 * w)) >= 2
                ):
                    continue
                x = delta[fl]
                y = dm[fl]

                def fun(v):
                    dt, h, s, c = v
                    return (
                        h * np.maximum(0, 1 - ((x - dt) / s) ** 2) ** 1.4 + c - y
                    ) / sig

                fit = least_squares(
                    fun,
                    [0, max(0.1, np.median(dm[in0])), w, 0],
                    bounds=(
                        [-0.7 * w, 0, 0.4 * w, -np.inf],
                        [0.7 * w, np.inf, 1.65 * w, np.inf],
                    ),
                    loss="soft_l1",
                    f_scale=2.0,
                )
                e = np.sqrt(np.maximum(0, np.diag(np.linalg.pinv(fit.jac.T @ fit.jac))))
                dt, h, s, c = fit.x
                mid = r.epoch + off + z * r.P_ZTF + dt
                rows.append(
                    [
                        sec,
                        ab,
                        int(z),
                        mid,
                        h,
                        s,
                        dt * 1440,
                        e[0] * 1440,
                        h > 4 * e[1] and e[0] * 1440 < 14,
                    ]
                )
    times = pd.DataFrame(
        rows, columns="sector ab cycle HJD depth hw offset_min formal_min good".split()
    ).sort_values("HJD")
    times.to_csv("TIC235443083-times.csv", index=False)
    print(
        times.groupby(["sector", "ab"])
        .agg({"good": ["sum", "size"], "offset_min": "median"})
        .round(2)
    )
    fit = times[times.good]
    X = np.stack([np.ones(len(fit)), fit.cycle.values, fit.ab == "B"], axis=1).astype(
        float
    )
    W = np.diag((1440 / np.hypot(fit.formal_min.values, 2.0)) ** 2)
    cov = np.linalg.inv(X.T @ W @ X)
    v = cov @ X.T @ W @ (fit.HJD - r.epoch)
    err = np.sqrt(np.diag(cov))
    res = 1440 * (fit.HJD - r.epoch - X @ v)
    print("fit epoch,P,offset", v, err, "rms", np.std(res))
    pd.DataFrame(
        [
            dict(
                TIC="235443083",
                A_HJD=r.epoch + v[0],
                P_tess=v[1],
                P_formal_err=err[1],
                B_off=v[2],
                phase=v[2] / v[1] % 1,
                times=len(fit),
                rms_min=np.std(res),
            )
        ]
    ).to_csv("clock413.csv", index=False)


if __name__ == "__main__":
    run()
