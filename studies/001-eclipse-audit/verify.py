"""Check the release and run the offline analyses in temporary directories."""

import argparse
import csv
import hashlib
import json
import os
import re
import stat
import subprocess
import sys
import zipfile
from pathlib import Path, PurePosixPath, PureWindowsPath
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
# This digest pins the complete inventory, including analysis scripts.
INVENTORY_SHA256 = "2cbb9e84c9eed40357fc7604a47d80eddf653ebd791e475263f2fdea6dabc566"
BUNDLES = {
    "field": ("field",),
    "periods": ("audit", "ztf", "tess-a", "tess-b", "tess-repeat"),
}
MAX_ENTRY = 32 * 1024**2
MAX_TOTAL = 384 * 1024**2


class InvalidRelease(ValueError):
    """The input is inconsistent with the release inventory."""


def require(condition, message):
    if not condition:
        raise InvalidRelease(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def safe_path(root, name):
    require(
        isinstance(name, str) and bool(re.fullmatch(r"[\w./+-]+", name, re.ASCII)),
        "Invalid file name",
    )
    path = PurePosixPath(name)
    require(
        not path.is_absolute()
        and ".." not in path.parts
        and str(path) == name
        and name != ".",
        f"Unsafe path {name}",
    )
    p = root
    for part in path.parts:
        p = p / part
        require(
            not part.endswith(".")
            and not p.is_symlink()
            and not p.is_junction()
            and not PureWindowsPath(part).is_reserved(),
            f"Unsafe component {part}",
        )
    require(p.resolve().is_relative_to(root.resolve()), "Outside destination")
    return p


def verify_inventory(root, expected):
    p = safe_path(root, "inventory.json")
    require(
        p.is_file() and p.stat().st_size < 2_000_000,
        "Missing or invalid release inventory",
    )
    raw = p.read_bytes()
    require(
        hashlib.sha256(raw).hexdigest() == expected, "Release inventory digest mismatch"
    )
    files = json.loads(raw)
    require(isinstance(files, dict) and files, "Empty release inventory")
    for name, checksum in files.items():
        path = safe_path(root, name)
        require(
            path.is_file() and digest(path) == checksum,
            f"Missing or changed file {name}",
        )
    return len(files)


def unpack(path, parent, budget, ids=None):
    """Expand only input tables and numerical arrays, never code."""
    with zipfile.ZipFile(path) as z:
        require(0 < len(z.infolist()) <= 5000, "Unexpected member count")
        for item in z.infolist():
            require(item.filename == item.orig_filename, "Noncanonical member name")
            sample = re.fullmatch(
                r"(?:phot/[ztb]|blind[zt]/|second/)(\d+)\.(?:json|npy)", item.filename
            )
            if ids is not None and sample and sample[1] not in ids:
                continue
            dest = safe_path(parent, item.filename)
            require(
                not item.is_dir()
                and not stat.S_ISLNK(item.external_attr >> 16)
                and not (item.flag_bits & 1),
                "Unexpected member type",
            )
            require(
                dest.suffix in {".npy", ".csv", ".json"} and item.filename.isascii(),
                "Unexpected extension",
            )
            require(
                not dest.exists() and item.filename.casefold() not in budget["names"],
                "Duplicate member",
            )
            budget["names"].add(item.filename.casefold())
            require(
                0 <= item.file_size <= MAX_ENTRY
                and item.file_size <= budget["remaining"],
                "Evidence exceeds size limit",
            )
            budget["remaining"] -= item.file_size
            dest.parent.mkdir(parents=True, exist_ok=True)
            with z.open(item) as src, dest.open("xb") as dst:
                remaining = item.file_size
                while remaining:
                    block = src.read(min(1024**2, remaining))
                    require(block, "Truncated evidence")
                    dst.write(block)
                    remaining -= len(block)
                require(not src.read(1), "Unexpected extra data")


def run(part, temp, opts):
    here = temp / part
    here.mkdir()
    budget = {"names": set(), "remaining": MAX_TOTAL}
    ids = None
    if part == "periods" and not opts.full and not opts.all_peaks:
        with (ROOT / "catalog" / "review.csv").open(
            encoding="utf-8-sig", newline=""
        ) as f:
            ids = {r["seq"] for r in csv.DictReader(f)}
        require(len(ids) == 34, "Review table has changed")
    for key in BUNDLES.get(part, ()):
        unpack(ROOT / "evidence" / (key + ".zip"), here, budget, ids)
    command = [sys.executable, "-I", "-B", "-u"]
    if sys.flags.optimize:
        command.append("-O")
    # Use only the reviewed local analysis directory and isolated environment.
    command.extend(
        [
            "-c",
            "import sys, runpy; sys.path.insert(0,sys.argv.pop(1)); runpy.run_module('check',run_name='__main__')",
            str(ROOT / "analysis" / part),
            str(ROOT),
        ]
    )
    if opts.full or opts.all_peaks:
        command.append("--full")
    if opts.all_peaks:
        command.append("--all-peaks")
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        MPLCONFIGDIR=str(temp / "mpl"),
    )
    subprocess.run(command, cwd=here, check=True, env=env)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--integrity",
        action="store_true",
        help="Only verify the file inventory. No third-party packages needed.",
    )
    mode.add_argument(
        "--full",
        action="store_true",
        help="Recompute 1,000 scores and re-search the nine shortlisted systems.",
    )
    mode.add_argument(
        "--all-peaks",
        action="store_true",
        help="Also search every eligible archived time series afresh.",
    )
    parser.add_argument(
        "--study",
        choices=["targets", "field", "periods"],
        help="Limit numerical verification to one study.",
    )
    opts = parser.parse_args()
    n = verify_inventory(ROOT, INVENTORY_SHA256)
    print(f"Integrity OK | {n} files", flush=True)
    if opts.integrity:
        return
    with TemporaryDirectory(prefix="eb-") as t:
        for part in [opts.study] if opts.study else ["targets", "field", "periods"]:
            run(part, Path(t), opts)
    print("PASS | All requested checks completed.")


if __name__ == "__main__":
    try:
        main()
    except (
        OSError,
        ValueError,
        subprocess.CalledProcessError,
        zipfile.BadZipFile,
    ) as e:
        print(f"FAILED | {e}", file=sys.stderr)
        sys.exit(1)
