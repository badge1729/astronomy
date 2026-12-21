"""Rebuild the discovery overview, nine period comparisons and the historical checks."""

import argparse
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from verify import BUNDLES, INVENTORY_SHA256, ROOT, unpack, verify_inventory


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path, help="A new output directory")
    dest = p.parse_args().destination.absolute()
    if dest.exists():
        p.error("Choose a new output directory")
    verify_inventory(ROOT, INVENTORY_SHA256)
    with TemporaryDirectory(prefix="eb-plot-") as t:
        wd = Path(t)
        budget = {"remaining": 384 * 1024**2, "names": set()}
        with (ROOT / "catalog/revisions.csv").open(newline="", encoding="utf8") as fp:
            tics = {r["TIC"] for r in csv.DictReader(fp)}
        with (ROOT / "catalog/review.csv").open(newline="", encoding="utf-8-sig") as fp:
            ids = {r["seq"] for r in csv.DictReader(fp) if r["TIC"] in tics}
        for key in BUNDLES["periods"]:
            unpack(ROOT / "evidence" / (key + ".zip"), wd, budget, ids)
        field = wd / "field"
        field.mkdir()
        # This directory has its own filenames but shares the total size limit.
        field_budget = {"remaining": budget["remaining"], "names": set()}
        unpack(ROOT / "evidence/field.zip", field, field_budget)
        env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(wd / "mpl"))
        subprocess.run(
            [sys.executable, "-I", "-B", str(ROOT / "analysis/periods/figures.py")],
            cwd=wd,
            env=env,
            check=True,
        )
        names = {f"tic-{k}.png" for k in tics} | {
            "historical-eclipses.png", "discoveries.png"
        }
        if {f.name for f in (wd / "fig").glob("*.png")} != names or len(names) != 11:
            raise ValueError("Missing comparison plot")
        shutil.copytree(wd / "fig", dest)
        print("Wrote 11 figures to", dest)


if __name__ == "__main__":
    main()
