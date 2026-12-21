"""Blind frequency search. Only time, photometry and measurement errors enter here."""

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.ndimage import gaussian_filter1d


def weight(e):
    w = 1 / np.square(e)
    w = np.clip(w, 0.025 * np.median(w), 6 * np.median(w))
    return w / w.mean()


def getpeaks(t, y, e, space=False):
    span = np.ptp(t)
    w = weight(e)
    low = 1 / (min(span / 1.85, 18.0) if space else 60.0)
    dt = 1 / (span * (14 if space else 5))
    z = np.arange(low, 10.0, dt)
    yt = y - np.average(y, weights=w)
    ls = LombScargle(t, yt, dy=1 / np.sqrt(w))
    pow = ls.power(z, method="fast", assume_regular_frequency=True)
    inds = np.where((pow > np.roll(pow, 1)) & (pow > np.roll(pow, -1)))[0]
    if len(inds) == 0:
        return [], 0, 0
    pk = inds[np.argsort(-pow[inds])[:10]]
    fs = list(z[pk[:6]])
    mx = pow[pk[0]]
    # smooth, high-amplitude periodic systems are well represented by their harmonics
    if mx < 0.42:
        box = BoxLeastSquares(t, -yt, dy=1 / np.sqrt(w))
        for lo, hi, du, step in [
            (low, 0.55, [0.07, 0.13, 0.21], 0.026),
            (0.55, 2.3, [0.043, 0.085, 0.145], 0.062),
            (2.3, 6.4, [0.029, 0.057], 0.11),
        ]:
            if lo >= hi:
                continue
            freq = np.arange(lo, hi, step / span)
            pp = box.power(1 / freq[::-1], du, oversample=2)
            ix = np.argpartition(pp.power, -min(len(pp.power), 20))[-20:]
            more = []
            for j in ix[np.argsort(-pp.power[ix])]:
                fc = 1 / pp.period[j]
                if all(abs(fc - k) > 0.4 / span for k in more):
                    more.append(fc)
                if len(more) == 2:
                    break
            fs += more
    return fs, float(mx), float(z[pk[0]])


def folded(t, y, w, freq, n=96, s=1.32):
    # Interpolate between bin centers
    v = ((t - 59000) * freq % 1) * n
    k = np.floor(v).astype(int) % n
    u = v - np.floor(v)

    def bins(b):
        return np.bincount(k, b * (1 - u), minlength=n) + np.bincount(
            (k + 1) % n, b * u, minlength=n
        )

    yy = gaussian_filter1d(bins(w * y), s, mode="wrap")
    ww = gaussian_filter1d(bins(w), s, mode="wrap")
    return yy / np.maximum(ww, 0.055 * w.sum() / n)


def predict(t, freq, curve):
    v = ((t - 59000) * freq % 1) * len(curve)
    i = np.floor(v).astype(int)
    a = v - i
    return curve[i % len(curve)] * (1 - a) + curve[(i + 1) % len(curve)] * a


def merit(t, y, w, fs, n=80, space=False):
    # Local kernel regression in circular phase bins, with weak shrinkage in poorly sampled bins.
    if not len(fs):
        return np.array([])
    t = t - 59000
    y = y - np.average(y, weights=w)
    den = np.sum(y * y * w)
    if den <= 0:
        return np.zeros(len(fs))
    ret = []
    for start in range(0, len(fs), 48):
        f = np.array(fs[start : start + 48])
        m = len(f)
        ph = t[None, :] * f[:, None]
        v = (ph - np.floor(ph)) * n
        idx = np.floor(v).astype(int)
        h = v - idx
        off = np.arange(m)[:, None] * n
        a = (idx % n + off).ravel()
        b = ((idx + 1) % n + off).ravel()

        def agg(q):
            return (
                np.bincount(a, (q * (1 - h)).ravel(), minlength=m * n)
                + np.bincount(b, (q * h).ravel(), minlength=m * n)
            ).reshape(m, n)

        cnt = agg(w)
        sig = agg(y * w)
        score = []
        for rad in [1.0, 2.5]:
            model = gaussian_filter1d(sig, rad, mode="wrap", axis=1) / (
                gaussian_filter1d(cnt, rad, mode="wrap", axis=1) + 0.028 * w.sum() / n
            )
            score.append(np.sum(2 * model * sig - model**2 * cnt, axis=1) / den)
        ret.extend(np.maximum(*score))
    return np.array(ret)


def optimize(t, y, e, fs, space=False):
    if not fs:
        return np.nan, 0.0
    span = np.ptp(t)
    w = weight(e)
    fmin = 1 / (min(span / 1.85, 18.0) if space else 60.0)
    trial = np.array(
        sorted(
            {
                f * k
                for f in fs
                for k in [0.25, 1 / 3, 0.5, 1, 2, 3]
                if fmin <= f * k <= 10.0
            }
        )
    )
    if not len(trial):
        return np.nan, 0.0
    test = (trial[:, None] + np.arange(-3, 4)[None, :] * 0.042 / span).ravel()
    score = merit(t, y, w, test)
    best = []
    for j in np.argsort(-score):
        if all(abs(test[j] - k) > 0.24 / span for k in best):
            best.append(test[j])
        if len(best) >= 6:
            break
    trial = (np.array(best)[:, None] + np.arange(-6, 7)[None, :] * 0.008 / span).ravel()
    score = merit(t, y, w, trial)
    peak = trial[score.argmax()]
    # Prefer simpler repeated folds when integer aliases explain essentially the same variance
    competitors = peak * np.array([0.5, 1 / 3, 1.0, 2.0, 3.0, 4.0])
    test = (competitors[:, None] + np.arange(-6, 7)[None, :] * 0.004 / span).ravel()
    test = test[(test >= fmin) & (test <= 10.0)]
    if len(test) == 0:
        return np.nan, 0.0
    score = merit(t, y, w, test)
    opt = np.argmax(score)
    peak = test[opt]
    ok = (score > score[opt] - max(0.01, 0.025 * score[opt])) & (test > 1.5 * peak)
    if np.any(ok) and not space:
        f = test[ok]
        peak = f[score[ok].argmax()]
    final = peak + np.arange(-8, 9) * 0.0012 / span
    stat = merit(t, y, w, final)
    return final[stat.argmax()], stat.max()
