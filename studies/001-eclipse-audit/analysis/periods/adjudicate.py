"""Evaluate the blind solutions on withheld nights and compare with Gaia."""

import json
from pathlib import Path

import numpy as np
from blind import folded, merit, predict, weight


def corr(x, y, w=None):
    if len(x) < 4:
        return np.nan
    xa = x - np.average(x, weights=w)
    ya = y - np.average(y, weights=w)
    return np.average(xa * ya, weights=w) / np.sqrt(
        max(1.0e-16, np.average(xa**2, weights=w) * np.average(ya**2, weights=w))
    )


def fitfold(A, f):
    t, y, e, b, H, _ = A.T
    use = H == 0
    out = ~use
    w = weight(e)
    m = folded(t[use], y[use], w[use], f)
    pred = predict(t[out], f, m)
    obs = y[out]
    val = corr(pred, obs, w[out])
    strength = 1 - np.sum(w[out] * (pred - obs) ** 2) / max(
        1.0e-12, np.sum(w[out] * (obs - np.average(y[use], weights=w[use])) ** 2)
    )
    return m, val, strength


def types(f, g, tol=0.001):
    if not np.isfinite(f * g) or min(f, g) <= 0:
        return "missing"
    x = f / g
    if abs(x - 1) <= tol:
        return "same"
    if abs(x * 0.5 - 1) <= tol or abs(x * 2 - 1) <= tol:
        return "factor 2"
    if any(abs(x * k - 1) <= tol or abs(x / k - 1) <= tol for k in [3, 4, 5, 6, 7, 8]):
        return "other harmonic"
    return "distinct"


def agree(f, g, span):
    if not np.isfinite(f * g * span) or min(f, g) <= 0:
        return False
    return any(abs(f * k - g) <= max(0.1 / span, 0.001 * g) for k in [0.5, 1, 2])


def compare(i, ref):
    z = Path(f"blindz/{i}.json")
    t = Path(f"blindt/{i}.json")
    if not z.exists() or not t.exists():
        return
    Z = json.loads(z.read_text())
    T = json.loads(t.read_text())
    f = Z.get("f", np.nan)
    tf = T.get("f", np.nan)
    span = T.get("span", np.nan)
    g = ref.frequency
    base = dict(
        seq=i,
        source_id=ref.source_id,
        ra=ref.ra,
        dec=ref.dec,
        G=ref.phot_g_mean_mag,
        circle=ref.region,
        gaia_period=1 / g,
        gaia_rank=ref.global_ranking,
        gaia_model=ref.model_type,
        gaia_n=ref.g_num_obs,
        gaia_fractional_error=ref.frequency_error / g,
        z_n=Z["n"],
        z_test=Z.get("held", 0),
        ztf_fold=1 / f,
        ztf_score=Z.get("score"),
        tess_n=T["n"],
        sector=T.get("sector"),
        tess_span=span,
        tess_fold=1 / tf,
        tess_score=T.get("score"),
        group=types(f, g),
        zt_good=False,
        both=False,
        tess_match_gaia=agree(tf, g, span),
    )
    if not np.isfinite(f) or Z.get("held", 0) < 30:
        return base
    A = np.load(f"phot/z{i}.npy")
    m, val, strength = fitfold(A, f)
    good = bool(val >= 0.35 and strength >= 0.10)
    base.update(z_corr=val, z_r2=strength, zt_good=good)
    if np.isfinite(tf):
        B = np.load(f"phot/t{i}.npy")
        pr = predict(B[:, 0], f, m)
        r = corr(pr, B[:, 1])
        rc = corr(pr, B[:, 2])
        match = agree(tf, f, span)
        base.update(
            tess_match_ztf=match,
            tess_corr=r,
            tess_simple_corr=rc,
            both=bool(good and match and r >= 0.15),
        )
    if good:
        gm, gval, gr2 = fitfold(A, g)
        base.update(gaia_fixed_r2=gr2, gaia_fixed_corr=gval)
        if base["group"] in ["distinct", "other harmonic"]:
            train = A[:, 4] == 0
            tt, yy, ee = A[train, :3].T
            # find best fold near each of Gaia's fundamental and 2:1 aliases on training only
            ga = []
            for k in [0.5, 1.0, 2.0]:
                span0 = np.ptp(tt)
                n = int(np.ceil(g * k * 0.001 * span0 / 0.05))
                fs = g * k * (1 + np.linspace(-0.001, 0.001, 2 * n + 1))
                score = merit(tt, yy, weight(ee), fs)
                peak = fs[score.argmax()]
                fs = peak + np.arange(-10, 11) * 0.003 / span0
                fs = fs[abs(fs / (g * k) - 1) <= 0.001000001]
                score = merit(tt, yy, weight(ee), fs)
                gf = fs[score.argmax()]
                gs, gv, gr = fitfold(A, gf)
                ga.append([gf, gr, gv])
            # deliberately give the catalog the best of three held-out values
            best = max(ga, key=lambda v: v[1])
            base.update(
                gaia_near_fold=1 / best[0],
                gaia_near_r2=best[1],
                gaia_near_corr=best[2],
                delta_r2=strength - best[1],
            )
    return base
