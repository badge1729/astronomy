import json
from pathlib import Path

import numpy as np
import pandas as pd
from adjudicate import agree, corr, fitfold
from blind import folded, merit, predict, weight
from scipy.signal import find_peaks


def independent():
    rows = []
    for r in pd.read_csv("review.csv").itertuples():
        i = r.seq
        if Path(f"second/{i}.json").exists():
            data = json.loads(Path(f"second/{i}.json").read_text())
            B = np.load(f"phot/b{i}.npy")
            A = np.load(f"phot/z{i}.npy")
            m = fitfold(A, 1 / r.ztf_fold)[0]
            pr = predict(B[:, 0], 1 / r.ztf_fold, m)
            rr = corr(pr, B[:, 1])
            rc = corr(pr, B[:, 2])
            f = data["frequency"]
            ok = agree(f, 1 / r.ztf_fold, data["span"])
            agreeg = agree(f, 1 / r.gaia_period, data["span"])
            rows.append(
                [
                    i,
                    data["sector"],
                    1 / f,
                    rr,
                    rc,
                    ok,
                    agreeg,
                    ok and not agreeg and rr >= 0.15 and rc > 0.1,
                ]
            )
    df = pd.DataFrame(
        rows,
        columns="seq second_sector second_fold second_corr second_simple second_same second_gaia replicated".split(),
    )
    df.to_csv("second.csv", index=False)


def depths(t, y, p, zero):
    smooth = folded(t - zero + 59000, y, np.ones(len(y)), 1 / p, n=160, s=1.4)
    peaks, props = find_peaks(
        np.tile(smooth, 3), distance=23, prominence=0.08 * np.ptp(smooth)
    )
    peaks = peaks[(peaks >= 160) & (peaks < 320)] - 160
    peaks = peaks[np.argsort(-smooth[peaks])]
    if len(peaks) < 2:
        return np.nan, np.nan, np.nan
    ph = peaks[:2] / 160
    dep = smooth[peaks[:2]] - np.median(smooth)
    return dep[0], dep[1], abs(((ph[0] - ph[1] + 0.5) % 1) - 0.5)


def refit():
    df = pd.read_csv("review.csv", dtype={"TIC": str}).merge(
        pd.read_csv("second.csv"), on="seq", how="left"
    )
    fits = []
    for r in df.itertuples():
        i = r.seq
        A = np.load(f"phot/z{i}.npy")
        f = 1 / r.ztf_fold
        t, y, e, _, _, _ = A.T
        trial = f + np.arange(-45, 46) * 0.00065 / np.ptp(t)

        def best(who):
            merit0 = merit(t[who], y[who], weight(e[who]), trial, n=120)
            return 1 / trial[np.argmax(merit0)]

        p = best(t > 0)
        years = np.floor((t - 58000) / 365.25)
        pp = [best(years != yr) for yr in np.unique(years) if sum(years == yr) >= 12]
        jack = np.std(pp) * np.sqrt(max(1, len(pp) - 1))
        Z, signal, sep = depths(t, y, p, 59000)
        B = np.load(f"phot/t{i}.npy")
        v, w, tsep = depths(B[:, 0], B[:, 1], p, 59000)
        fits.append([i, p, jack, Z, signal, sep, tsep])
    params = pd.DataFrame(
        fits,
        columns="seq refined_fold jackknife_d ZTF_high ZTF_low ZTF_spacing TESS_spacing".split(),
    )
    out = df.merge(params, on="seq")
    out["repeat_priority"] = out.priority & (out.replicated == True)
    out["two_dips"] = (
        (out.ZTF_low > 0.045)
        & (out.ZTF_low > 0.15 * out.ZTF_high)
        & ((out.ZTF_spacing - out.TESS_spacing).abs() < 0.04)
        & (out.ZTF_spacing > 0.2)
    )
    out = out.sort_values(["repeat_priority", "two_dips", "tess_corr"], ascending=False)
    out.to_csv("leads.csv", index=False)
    print(
        "leads",
        len(out),
        "priority",
        out.priority.sum(),
        "second covered",
        out.second_corr.notna().sum(),
        "repeated",
        (out.replicated == True).sum(),
        "repeat priority",
        out.repeat_priority.sum(),
        "two dips",
        sum(out.repeat_priority & out.two_dips),
    )
    print(
        out[
            [
                "seq",
                "TIC",
                "gaia_period",
                "refined_fold",
                "ZTF_high",
                "ZTF_low",
                "ZTF_spacing",
                "TESS_spacing",
                "second_corr",
                "gaia_corr",
                "repeat_priority",
                "two_dips",
            ]
        ]
        .round(5)
        .head(16)
        .to_string(index=False)
    )


if __name__ == "__main__":
    independent()
    refit()
