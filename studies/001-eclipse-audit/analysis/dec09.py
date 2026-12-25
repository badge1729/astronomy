"""Offline recheck of the December 9 primary eclipse in the December 15 TESS snapshot."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

ROOT = Path(__file__).resolve().parents[1]
P,T0,OFF=19.00515493234799,2459217.808683717,-7.7524198123727395
# Use the same 0.0008 d UTC-to-TDB approximation as in the joint fit.
CENTERS={'Dec02_B':T0+114*P+OFF-2457000+.0008,'Dec09_A':T0+114*P-2457000+.0008,'Dec21_B':T0+115*P+OFF-2457000+.0008}

def extract():
    """Reduce the unmodified TESSCut FLUX, TIME and QUALITY columns."""
    with np.load(ROOT / "evidence/targets/761405666/sector111-dec15.npz", allow_pickle=False) as a:
        q = a["quality"].astype("int64")
        raw = a["flux"].astype(float)
        t = a["time"].astype(float)
        pos = a["pos"]
    keep = ((q & ~2048) == 0) & np.isfinite(t) & np.isfinite(raw[:, 4, 4])
    t, q, raw = t[keep], q[keep], raw[keep]
    v, u = np.mgrid[:9, :9]
    r2 = (u - pos[0]) ** 2 + (v - pos[1]) ** 2
    wt = np.exp(-0.5 * r2 / 0.57 ** 2)
    wt /= wt.sum()
    sky = np.nanmedian(raw[:, r2 > 6], axis=1)
    f = raw - sky[:, None, None]
    f -= np.nanmedian(f, axis=0)
    y = (f * wt).sum(axis=(1, 2)) / (wt ** 2).sum()
    dt = np.median(np.diff(t))
    blocks = np.cumsum(np.diff(t, prepend=t[0]) > 0.04)
    smoothed = np.zeros_like(f)
    for b in np.unique(blocks):
        ix = blocks == b
        smoothed[ix] = f[ix] - median_filter(f[ix], size=(int(0.58 / dt) // 2 * 2 + 1, 1, 1))
    simple = np.zeros_like(y)
    for b in np.unique(blocks):
        ix = blocks == b
        simple[ix] = y[ix] - median_filter(y[ix], size=int(0.58 / dt) // 2 * 2 + 1)
    regressors = smoothed[:, r2 > 3.2]
    regressors /= np.maximum(np.nanmedian(np.abs(regressors), axis=0), 0.2)
    regressors = np.nan_to_num(regressors)
    ok = np.isfinite(simple)
    for tc in CENTERS.values():
        ok &= abs(t - tc) > 0.17
    use = ok.copy()
    for _ in range(3):
        X = regressors[use]
        coef = np.linalg.solve(X.T @ X + 2 * len(simple) * np.eye(X.shape[1]), X.T @ simple[use])
        flux = simple - regressors @ coef
        use = ok & (abs(flux) < np.nanmedian(abs(flux)) * 6)
    frame = pd.DataFrame(dict(btjd=t, quality=q, corrected=flux, simple=simple, sky=sky, block=blocks))
    return frame, smoothed, pos

def scan(d, name, col='corrected', strict=False):
    if strict:
        d = d[d.quality == 0]
    t = d.btjd.to_numpy()
    mid = CENTERS[name]
    half = (0.07800744 if name[-1] == 'B' else 0.11147814) * 0.6
    if len(t) == 0 or not np.any(abs(t - mid) < half):
        return dict(event=name, series=col, strict=strict, status='no center data')
    y = d[col].to_numpy()
    n = 1.4826 * np.nanmedian(abs(y - np.nanmedian(y)))
    y = np.clip(y, -4 * n, 4 * n)
    centers = np.r_[mid, np.arange(t.min(), t.max(), 5 / 1440)]
    keep = np.ones(len(centers), dtype=bool)
    for other in CENTERS.values():
        keep[1:] &= abs(centers[1:] - other) > 0.38
    c = centers[keep]
    sums = np.r_[0, np.cumsum(y)]

    def window(lo, hi):
        i = np.searchsorted(t, c + lo)
        j = np.searchsorted(t, c + hi)
        return ((sums[j] - sums[i]) / np.maximum(j - i, 1), j - i)
    left, nl = window(-5 / 24, -3 / 24)
    right, nr = window(3 / 24, 5 / 24)
    core, nc = window(-half, half)
    diff = (left + right) / 2 - core
    valid = (nl >= 21) & (nr >= 21) & (nc >= int(half * 2 * 432 * 0.6))
    ctrl = diff[1:][valid[1:]]
    out = dict(event=name, series=col, strict=strict, center_btjd=mid, core=int(nc[0]), before=int(nl[0]), after=int(nr[0]), stray_warning=int((d.loc[abs(t - mid) < half, 'quality'] == 2048).sum()))
    if not valid[0] or len(ctrl) < 30:
        return dict(out, status='incomplete coverage')
    return dict(out, status='measured', deficit=float(diff[0]), before_minus_core=float(left[0] - core[0]), after_minus_core=float(right[0] - core[0]), control_sd=float(np.std(ctrl)), n_windows=len(ctrl), as_deep=int(np.sum(ctrl >= diff[0])))


def sensitivity(d):
    """Keep the core fixed, vary only the two symmetric comparison windows."""
    clean = d[d.quality == 0]
    rows = []
    h = 24 * (clean.btjd - CENTERS['Dec09_A'])
    core = abs(h) < .11147814 * .6 * 24
    for col in ['corrected', 'simple']:
        y = clean[col]
        limit = 4 * 1.4826 * np.median(abs(y - np.median(y)))
        y = y.clip(-limit, limit)
        for start in [3, 3.5, 4, 4.5, 5]:
            before = y[(-start - 2 <= h) & (h < -start)]
            after = y[(start <= h) & (h < start + 2)]
            if min(len(before), len(after)) < 21:
                continue
            left, right = before.mean() - y[core].mean(), after.mean() - y[core].mean()
            rows.append([col, start, start + 2, len(before), len(after), left, right, (left + right) / 2])
    return pd.DataFrame(rows, columns='series start_h end_h n_before n_after before_minus_core after_minus_core deficit'.split())


def main():
    d, pixels, pos = extract()
    out = ROOT / 'results'
    h = (d.btjd - CENTERS['Dec09_A']) * 24
    use = (d.quality == 0) & (abs(h) < 7)
    sample = d.loc[use].copy()
    sample['hours'] = h[use]
    sample.to_csv(out / 'dec09-flux.csv', index=False, lineterminator='\n')
    core = use & (abs(h) < .11147814 * .6 * 24)
    left = use & (h >= -5) & (h < -3)
    right = use & (h >= 3) & (h < 5)
    image = (pixels[left].mean(0) + pixels[right].mean(0)) / 2 - pixels[core].mean(0)
    np.savetxt(out / 'dec09-pixels.csv', image, delimiter=',')
    checks = pd.DataFrame([scan(d, 'Dec09_A', col, strict)
                           for strict in [True, False] for col in ['corrected', 'simple']])
    trials = sensitivity(d)
    for name, table in [('controls', checks), ('baselines', trials)]:
        print(table.round(4).to_string(index=False))
        table.to_csv(out / f'dec09-{name}.csv', index=False, lineterminator='\n')
    plot(sample, image, pos)



def plot(sample, image, pos):
    from matplotlib.figure import Figure

    stars = pd.read_csv(ROOT / 'catalog/761405666-neighbors.csv', dtype={'Source': str})
    f = Figure(figsize=(12, 5.4))
    ax, bx = f.subplots(1, 2, gridspec_kw={'width_ratios': [1.7, 1]})
    f.subplots_adjust(left=.078, right=.937, top=.72, bottom=.24, wspace=.18)
    f.text(.047, .90, 'TIC 761405666    /    The December 9 dip', fontsize=19, weight='bold')
    f.text(.047, .82, 'TESS sector 111      /      December 2026      /      Camera 1, CCD 3      /      Unflagged exposures', fontsize=11)
    for col, color in [('simple', '#b4581b'), ('corrected', '#075a86')]:
        y = sample.groupby((sample.hours * 2).round() / 2)[col].mean()
        ax.plot(y.index, y, '.-', color=color, label=col.capitalize(), lw=1.6, ms=7)
    ax.axvspan(-1.605, 1.605, color='#9399ac', alpha=.2)
    for x in [-5, 3]:
        ax.axvspan(x, x + 2, color='#238559', alpha=.14)
    ax.set(xlabel='Hours from the predicted center', ylabel='Detrended flux (electrons/s)', xlim=(-7, 7))
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('Half-hour means', loc='left', weight='bold')
    ax.legend(ncol=2, frameon=False, fontsize=9, loc='lower left')
    limit = abs(image).max()
    heat = bx.imshow(image, cmap='RdBu_r', origin='lower', vmin=-limit, vmax=limit)
    bx.scatter(stars.x[1:], stars.y[1:], s=29, facecolors='none', edgecolors='black', linewidths=.85)
    bx.scatter(*pos, s=130, color='#ffdf26', marker='+', linewidths=2.4)
    bx.set(xlim=(1.5, 7.5), ylim=(1.5, 7.5))
    bx.set_title('Pixel flux loss (electrons/s)', weight='bold')
    f.colorbar(heat, ax=bx, fraction=.05, pad=.04)
    f.text(.047, .087, 'Gray marks the eclipse core. Green marks the two baseline windows. Red pixels dimmed relative to the baseline.', fontsize=10)
    f.text(.047, .035, 'The yellow cross marks the target. Circles show other Gaia DR3 sources within 45 arcseconds. Several fall in the same pixels.', fontsize=10)
    f.savefig(ROOT / 'figures/dec09.png', dpi=170)


if __name__ == '__main__':
    main()

