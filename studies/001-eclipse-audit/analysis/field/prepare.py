import glob
import time
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

duckdb.sql("set threads=3")


def fetch(f):
    # Epoch counts before the per-measurement quality cut
    from re import fullmatch

    if not fullmatch(
        r"(?:\.\./)?ztf_000(?:514|513|461)_z[rg]_c[0-9]{2}_q[1-4]_dr24\.parquet", f
    ):
        raise ValueError("Unexpected ZTF file")
    return duckdb.sql(
        f"""select objectid as oid,objra as ra,objdec as dec,list_median(mag) as med,list_mad(mag) as mad,hmjd,mag,magerr,catflags from '{f}' where nepochs>=120 and list_median(mag) between 13.5 and 20 and list_mad(mag)<0.09"""
    ).fetchnumpy()


def extract(b, k):
    t = b["hmjd"][k]
    m = b["mag"][k]
    e = b["magerr"][k]
    f = b["catflags"][k]
    ok = (f == 0) & (e > 0.001) & (e < 0.12)
    if ok.sum() < 120:
        return
    t, m, e = t[ok], m[ok], e[ok]
    med = np.median(m)
    y = m - med
    mad = np.median(abs(y))
    if mad >= 0.065:
        return
    err = np.maximum(e, np.maximum(0.010, mad * 1.25))
    return t, y, err, med, mad


def calculate(rfile):
    tag = Path(rfile).name[7:10] + Path(rfile).name[13:20]
    out = Path("pool" + tag + ".csv")
    if out.exists() or not Path(rfile.replace("_zr", "_zg")).exists():
        return
    t0 = time.time()
    print("start", tag, flush=True)
    b, c = fetch(rfile), fetch(rfile.replace("_zr", "_zg"))

    def xy(k):
        return np.stack([k["ra"] * 0.98, k["dec"]], axis=1)

    dist, gi = cKDTree(xy(c)).query(xy(b))
    ri = cKDTree(xy(b)).query(xy(c))[1]
    pool = []
    save = {}
    for i in np.where(
        (dist < 0.85 / 3600)
        & (b["med"] >= 14)
        & (b["med"] <= 19)
        & (c["med"][gi] < 19.7)
        & (ri[gi] == np.arange(len(gi)))
    )[0]:
        j = gi[i]
        r, g = extract(b, i), extract(c, j)
        if r is None or g is None:
            continue
        t, y, e = [np.concatenate([r[h], g[h]]) for h in range(3)]
        sig = y / e
        hit = (y >= 0.10) & (sig >= 4.0)
        n = int(hit.sum())
        sel = False
        if (
            n >= 6
            and n < 0.14 * len(t)
            and hit[: len(r[0])].any()
            and hit[len(r[0]) :].any()
            and np.sum((y < -0.10) & (sig < -4)) <= max(2, 0.42 * n)
            and np.unique(t[hit].astype(int)).size >= 5
        ):
            sel = True
            band = np.zeros(len(t))
            band[len(r[0]) :] = 1
            save[str(b["oid"][i])] = np.stack([t, y, e, band], axis=1)[np.argsort(t)]
        pool.append(
            [
                b["oid"][i],
                c["oid"][j],
                b["ra"][i],
                b["dec"][i],
                r[3],
                g[3],
                len(r[0]),
                len(g[0]),
                r[4],
                g[4],
                n,
                sel,
            ]
        )
    df = pd.DataFrame(pool, columns="rid gid ra dec r g nr ng madr madg nd sel".split())
    np.savez("light" + tag + ".npz", **save)
    df.to_csv(out, index=False)
    print(tag, len(df), len(save), np.round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    for f in sorted(glob.glob("../ztf_000514_zr*.parquet")) + sorted(
        glob.glob("ztf*_zr*.parquet")
    ):
        calculate(Path(f).as_posix())
