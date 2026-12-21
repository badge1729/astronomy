"""Refit three targeted systems and compare their motions and eclipse schedules."""

import contextlib
import io
import runpy
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from models import events, independent, jack, zfit


def close(calculated, expected, label, atol=3e-7):
    if not np.allclose(calculated, expected, atol=atol, rtol=0):
        raise ValueError(f"Mismatch in {label}")


def main():
    root = Path(sys.argv[1])
    evidence = root / "evidence"
    data = evidence / "targets"
    field = pd.read_csv(root / "catalog/field-25.csv")
    p = field.set_index("TIC").period_d
    if not (len(field) == field.TIC.nunique() == field.Gaia_DR4.nunique() == 25):
        raise ValueError("Duplicate field targets")
    first = data / "761405666"
    reference = pd.read_csv(first / "fits.csv").query("label=='joint'").iloc[0]
    tab = pd.read_csv(first / "used.csv")
    if len(tab) != 1960 or tab.block.nunique() != 56:
        raise ValueError("Incomplete joint series")
    values, errs, _, _ = jack(tab, verbose=False)
    close(
        values[:3],
        [p.loc[761405666], reference.epoch - 2400000.5, reference.B_offset],
        "joint timing",
    )
    close(errs[0], reference.error_P, "block jackknife", atol=2e-6)
    pair = pd.read_csv(root / "catalog/timing-pair.csv").set_index("TIC")
    for k, tic in [("north", 235338359), ("south", 235491057)]:
        ref = pair.loc[tic]
        phot = pd.read_csv(data / (k + "phot.csv"))
        if len(phot) != ref.ZTF_N:
            raise ValueError("ZTF series size")
        x, _ = zfit(k, phot)
        close(x[0], p.loc[tic], f"{tic} period")
        close(
            x[:3],
            [ref.ZTF_period_d, ref.A_HJD_UTC - 2400000.5, ref.B_offset_d],
            f"{tic} ZTF ephemeris",
        )
        name = k + "space.csv"
        shutil.copyfile(data / name, name)
        fit, _, _ = independent(events(k, x))
        close(fit[1], ref.TESS_period_d, f"{tic} TESS fit", atol=3e-6)
    print(
        "Targeted systems | joint period, delete-one-block error and two ZTF/TESS fits reproduced."
    )
    assoc = evidence / "association"
    for name in ("shared.csv", "sources.csv", "controls.csv"):
        shutil.copyfile(assoc / name, name)
    with contextlib.redirect_stdout(io.StringIO()):
        for module in ["compare", "coincide"]:
            runpy.run_module(module, run_name="__main__")
    for filename in [
        "pairwise.csv",
        "matched_triples.csv",
        "phase_test.csv",
        "exclusive.csv",
    ]:
        calculated = pd.read_csv(filename)
        ref = pd.read_csv(assoc / filename)
        keys = (
            list(calculated.columns[:3])
            if filename == "phase_test.csv"
            else [calculated.columns[0]]
        )

        def ordered(t):
            return t.sort_values(keys, kind="stable").reset_index(drop=True)

        pd.testing.assert_frame_equal(
            ordered(calculated), ordered(ref), rtol=1e-6, atol=1e-7, check_exact=False
        )
    print(
        "Association | pairwise motion, matched controls and phase simulations reproduced."
    )


if __name__ == "__main__":
    main()
