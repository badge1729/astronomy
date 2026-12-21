import itertools
from pathlib import Path

import numpy as np
import pandas as pd

D = Path.cwd()
a = pd.read_csv(D / "sources.csv", dtype={"TIC": str, "source_id": str})
s = pd.read_csv(D / "shared.csv")
f = pd.read_csv(D / "controls.csv")
pairs = list(itertools.combinations([0, 1, 2], 2))
M = s[["delta_" + str(j) for j in range(3)]].values
dm = s[["dm_" + str(j) for j in range(3)]].values
stat = []
for i in range(3):
    selector = (M[:, i] < 0.65) & (np.sum(M < 1, axis=1) == 1)
    stat.append([a.TIC[i], selector.sum(), *np.median(dm[selector], axis=0)])
st = pd.DataFrame(
    stat, columns=["eclipsing_TIC", "exposures"] + ["dm_" + v for v in a.TIC]
)
st.to_csv(D / "exclusive.csv", index=False)
print(st.round(4).to_string(index=False))
print("all simultaneously non-eclipsed", np.sum((M >= 1).all(axis=1)))


def stats(A):
    # array: system x trial x variable
    mean_sep = np.sqrt(
        np.mean(
            [np.sum((A[i, :, :2] - A[j, :, :2]) ** 2, axis=-1) for i, j in pairs],
            axis=0,
        )
    )
    plx = A[:, :, 2]
    weights = 1 / A[:, :, 3] ** 2
    mean = (plx * weights).sum(axis=0) / weights.sum(axis=0)
    return np.array(
        [
            mean_sep,
            np.ptp(plx, axis=0),
            np.sum(weights * (plx - mean[None, :]) ** 2, axis=0),
        ]
    ).T


rng = np.random.default_rng(120425)
cols = ["pmra", "pmdec", "parallax", "parallax_error"]
obs = stats(a[cols].values[:, None, :])[0]
summary = []
for color, par in [(0, 0), (1, 0), (0, 1), (1, 1)]:
    pools = [
        df[(df.similar_color | bool(not color)) & (df.similar_parallax | bool(not par))]
        for _, df in f.groupby("target")
    ]
    sim = np.array(
        [q[cols].values[rng.integers(0, len(q), size=100000)] for q in pools]
    )
    k = stats(sim)
    for j, v in enumerate(["pairwise_rms_motion", "parallax_range", "parallax_chisq"]):
        summary.append(
            [
                bool(color),
                bool(par),
                *[len(q) for q in pools],
                v,
                obs[j],
                np.median(k[:, j]),
                sum(k[:, j] <= obs[j]),
                len(k),
            ]
        )
tab = pd.DataFrame(
    summary,
    columns=[
        "similar_color",
        "similar_parallax",
        "pool_19",
        "pool_7",
        "pool_21",
        "metric",
        "observed",
        "median",
        "as_small_or_smaller",
        "draws",
    ],
)
print(tab.to_string(index=False))
tab.to_csv(D / "matched_triples.csv", index=False)
