"""ZTF DR24 and TESS reductions. Inputs are local files from the survey archives."""

import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter


def zload(filename, i, ra, dec):
    fn = Path(filename)
    if not isinstance(i, int) or not 1 <= i <= 1000:
        raise ValueError("Expected a sample index between 1 and 1000")
    if not fn.exists():
        return
    if fn.stat().st_size > 128 * 1024**2:
        raise ValueError("ZTF file too large")
    a = pd.read_csv(fn)
    if "mjd" not in a:
        return
    r = {"ra": ra, "dec": dec}
    dx = (a.ra - float(r["ra"])) * np.cos(np.radians(float(r["dec"]))) * 3600
    dy = (a.dec - float(r["dec"])) * 3600
    a = (
        a[
            (np.hypot(dx, dy) < 0.72)
            & (a.catflags == 0)
            & (a.chi < 2.5)
            & (a.sharp.abs() < 0.50)
            & a.magerr.between(0.001, 0.13)
        ]
        .sort_values("mjd")
        .drop_duplicates("expid")
        .copy()
    )
    a = a[a.groupby("oid").mag.transform("size") >= 12].copy()
    if len(a) < 3:
        return
    a["dm"] = a.mag - a.groupby("oid").mag.transform("median")
    t = (a.hjd - 2400000.5).to_numpy()
    obs = a.dm.to_numpy()
    e = np.hypot(a.magerr, 0.015).values
    scale = max(0.02, 1.4826 * np.median(abs(obs)))
    y = np.clip(obs, -max(0.16, 5 * scale), max(0.7, 7 * scale))
    band = a.filtercode.map({"zr": 2, "zg": 1, "zi": 3}).values
    days = np.floor(a.mjd).astype(int).values
    uni, inv = np.unique(days, return_inverse=True)
    held = np.random.default_rng(7000 + i).permutation(len(uni))[inv] % 4 == 0
    v = np.bincount(inv)[inv]
    er = e * np.sqrt(v)
    A = np.stack([t, y, er, band, held.astype(float), obs], axis=1)
    return A


def tload(filename):
    """Read one local MAST 5-pixel cutout and produce both TESS reductions."""
    fn = Path(filename)
    if fn.stat().st_size > 128 * 1024**2:
        raise ValueError("Cutout archive too large")
    with zipfile.ZipFile(fn) as z:
        entries = z.infolist()
        if (
            len(entries) != 1
            or not entries[0].filename.lower().endswith(".fits")
            or entries[0].file_size > 128 * 1024**2
        ):
            raise ValueError("Expected one FITS member of at most 128 MiB")
        data = z.read(entries[0])
    with fits.open(io.BytesIO(data)) as h:
        if h[1].data["FLUX"].shape[1:] != (5, 5):
            raise ValueError("Expected a 5 by 5 cutout")
        a = h[1].data
        p = WCS(h[2].header).all_world2pix(
            [[h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]]], 0
        )[0]
        ok = (
            (a["QUALITY"] == 0)
            & np.isfinite(a["TIME"])
            & np.isfinite(a["FLUX"][:, 2, 2])
        )
        t = a["TIME"][ok] + 56999.5 - 0.0008
        f = a["FLUX"][ok].astype(float)
        sec = int(h[0].header["SECTOR"])
    if len(t) < 190:
        return
    sky = np.nanmedian(f, axis=0)
    rms = np.nanstd(sky)
    if (
        not np.isfinite(rms)
        or rms < 1
        or not np.isfinite(p).all()
        or np.linalg.norm(p - 2) > 1.8
    ):
        return
    y, x = np.mgrid[:5, :5]
    d = np.hypot(x - p[0], y - p[1])
    f = f - np.nanmedian(f[:, d > 1.9], axis=1)[:, None, None]
    f = f - np.nanmedian(f, axis=0)
    # Remove trends without using any candidate period. The same filter is applied to every pixel.
    h = np.floor((t - t[0]) * 24).astype(int)
    bins, ind = np.unique(h, return_inverse=True)
    ii = np.r_[0, np.where(np.diff(h))[0] + 1, len(h)]
    med = np.stack([np.nanmedian(f[l:r], axis=0) for l, r in zip(ii, ii[1:])])
    base = median_filter(med, size=(27, 1, 1), mode="nearest")
    a = -(f - base[ind])
    w = np.exp(-(d**2) / (2 * 0.59**2))
    norm = np.nansum(a * w, axis=(1, 2)) / np.sum(w**2)
    raw = norm - np.nanmedian(norm)
    outpix = a[:, d > 1.9]
    outpix = np.nan_to_num(
        outpix / np.maximum(np.nanmedian(abs(outpix), axis=0) * 1.4826, 0.05)
    )
    keep = np.isfinite(raw)
    for j in range(3):
        ct = outpix[keep]
        b = np.linalg.solve(
            ct.T @ ct + np.eye(ct.shape[1]) * len(ct) * 1.8, ct.T @ raw[keep]
        )
        res = raw - outpix @ b
        sig = max(0.01, 1.4826 * np.nanmedian(abs(res)))
        keep = abs(res) < 6 * sig
    good = np.isfinite(raw) & np.isfinite(res) & (t > t[0] + 0.15) & (t < t[-1] - 0.15)
    for v in np.flatnonzero(np.diff(t) > 0.08):
        good &= (t < t[v] - 0.1) | (t > t[v + 1] + 0.1)
    if good.sum() < 150:
        return
    return (
        np.stack([t[good], np.clip(res[good], -7 * sig, 8 * sig), raw[good]], axis=1),
        p,
        sec,
        rms,
    )
