"""Maintainer tool. Regenerate the integrity inventory only after reviewing a new snapshot."""

import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def git(*arguments):
    return subprocess.run(
        ["git", *arguments], cwd=ROOT, check=True, stdout=subprocess.PIPE
    ).stdout


def main():
    checkout = Path(git("rev-parse", "--show-toplevel").decode().strip()).resolve()
    if ROOT != checkout and ROOT != checkout / "studies" / "001-eclipse-audit":
        raise RuntimeError("Run from the Eclipse Audit study checkout")
    files = set(git("ls-files", "--cached", "-z", "--", ".").decode("utf8").split("\0")) - {
        "",
        "verify.py",
        "inventory.json",
    }
    for name in [
        "README.md",
        "catalog/field-25.csv",
        "catalog/audit.csv",
        "analysis/periods/check.py",
        "analysis/field/check.py",
        "requirements.lock",
    ]:
        if name not in files:
            raise RuntimeError(f"Refusing partial release without {name}")
    dirty = set(git("diff", "--name-only", "--relative", "-z", "--", ".").decode("utf8").split("\0")) & files
    if dirty:
        raise RuntimeError(
            f"Stage or revert changes to inventoried files first {sorted(dirty)}"
        )
    digests = {}
    for name in sorted(files):
        p = ROOT / name
        if (
            not re.fullmatch(r"[\w./+-]+", name, re.ASCII)
            or p.is_symlink()
            or not p.is_file()
            or not p.resolve().is_relative_to(ROOT)
        ):
            raise RuntimeError(f"Unsafe or missing tracked path {name}")
        with p.open("rb") as f:
            digests[name] = hashlib.file_digest(f, "sha256").hexdigest()
    body = (json.dumps(digests, indent=2, sort_keys=True) + "\n").encode()
    verifier = ROOT / "verify.py"
    new, n = re.subn(
        r'(?m)^INVENTORY_SHA256 = "[0-9a-f]{64}"$',
        'INVENTORY_SHA256 = "' + hashlib.sha256(body).hexdigest() + '"',
        verifier.read_text(encoding="utf8"),
    )
    if n != 1:
        raise RuntimeError("Missing digest constant in verifier")
    (ROOT / "inventory.json").write_bytes(body)
    verifier.write_bytes(new.encode("utf8"))
    print(
        f"Indexed {len(digests)} files. Review both generated changes before committing."
    )


if __name__ == "__main__":
    main()
