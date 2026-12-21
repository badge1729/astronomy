import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

D = Path.cwd()
a = pd.read_csv(D / "sources.csv", dtype={"TIC": str, "source_id": str})
s = pd.read_csv(D / "shared.csv")
p = a.period.values
z = np.deg2rad(a.ra.values)
d = np.deg2rad(a.dec.values)
sight = np.stack([np.cos(d) * np.cos(z), np.cos(d) * np.sin(z), np.sin(d)], axis=1)
east = np.stack([-np.sin(z), np.cos(z), np.zeros(len(d))], axis=1)
north = np.cross(sight, east)
mu = a.pmra.values[:, None] * east + a.pmdec.values[:, None] * north
rows = []
for i, j in itertools.combinations(range(3), 2):
    normal = np.cross(sight[i], sight[j])
    angle = np.arcsin(np.linalg.norm(normal))
    normal /= np.linalg.norm(normal)
    u = mu @ normal
    e = east @ normal * a.pmra_error
    n = north @ normal * a.pmdec_error
    sig = np.sqrt(e**2 + n**2 + 2 * e * n * a.pmra_pmdec_corr)
    delta = np.linalg.norm(
        a.loc[i, ["pmra", "pmdec"]].values.astype(float)
        - a.loc[j, ["pmra", "pmdec"]].values.astype(float)
    )
    print(i, j, "perpendicular components, errs", u[i], u[j], sig[i], sig[j])
    rows.append(
        [
            a.TIC[i],
            a.TIC[j],
            np.degrees(angle),
            6000 * np.sin(angle / 2),
            delta,
            delta * 4.74047 * 3,
            u[i],
            sig[i],
            u[j],
            sig[j],
            abs(u[i] - u[j]) * 4.74047 * 3,
        ]
    )
table = pd.DataFrame(
    rows,
    columns="TIC1 TIC2 angular_deg separation_pc_if_3kpc delta_mu_mas_yr approximate_delta_v_km_s_if_3kpc perp1_mas_yr err_perp1 perp2_mas_yr err_perp2 abs_delta_perp_km_s_if_3kpc".split(),
)
print(table.round(3).to_string(index=False))
table.to_csv(D / "pairwise.csv", index=False)
T = s[["hjd_0", "hjd_1", "hjd_2"]].values
B = s[["delta_0", "delta_1", "delta_2"]].values
selected = (B < 1).sum(axis=1) >= 2
print(
    s.loc[selected, ["expid", "dm_0", "dm_1", "dm_2"]].to_string(index=False),
    Time(T[selected, 0], format="jd").iso,
)
# Draw independent, uniform epochs holding all three periods, both durations and sampling fixed.
# Count exposures where the models overlap, not the number of photometric triggers.
rng = np.random.default_rng(5082)


def test(nsim=100000):
    results = []
    base = (T - a.epoch.values[None, :]) % p
    for k in range(0, nsim, 256):
        r = rng.random((min(256, nsim - k), 3)) * p
        nhit = np.zeros((len(r), len(s)), dtype=np.uint8)
        ncore = np.zeros_like(nhit)
        for i in range(3):
            y = base[None, :, i] - r[:, i, None]
            b = a.offset[i]

            def add(scale):
                w = scale * a.wa[i]
                v = scale * a.wb[i]
                return (
                    (abs(y) < w)
                    | (abs(y) > p[i] - w)
                    | (abs(y - b) < v)
                    | (abs(y - (b - np.sign(b) * p[i])) < v)
                )

            nhit += add(1)
            ncore += add(0.65)
        results.append(
            np.stack(
                [
                    (nhit >= 2).sum(axis=1),
                    (ncore >= 2).sum(axis=1),
                    (nhit == 3).sum(axis=1),
                ],
                axis=1,
            )
        )
    return np.vstack(results)


if __name__ == "__main__":
    m = test()
    for k, i in enumerate([3, 2, 1]):
        print(
            "timing metric",
            k,
            "trials",
            len(m),
            "cut",
            i,
            np.mean(m[:, k]),
            np.mean(m[:, k] >= i),
            np.percentile(m[:, k], [5, 50, 95]),
        )
    pd.DataFrame(m, columns=["double", "double_core", "triple"]).value_counts().rename(
        "draws"
    ).to_csv(D / "phase_test.csv")
