"""Negative cases run unchanged with and without Python optimization."""

import ast
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import verify


class InventoryTests(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name).resolve()
        clock = self.root / "clock413.csv"
        clock.write_bytes(b"P_tess\n3.198087859\n")
        self.manifest = self.root / "inventory.json"
        self.manifest.write_text(
            json.dumps({clock.name: verify.digest(clock)}), encoding="utf8"
        )
        self.expected = hashlib.sha256(self.manifest.read_bytes()).hexdigest()

    def check(self):
        return verify.verify_inventory(self.root, self.expected)

    def test_exact_copy(self):
        self.assertEqual(self.check(), 1)

    def test_altered_period(self):
        (self.root / "clock413.csv").write_bytes(b"P_tess\n99.00000000\n")
        self.assertRaises(verify.InvalidRelease, self.check)

    def test_missing_manifest(self):
        self.manifest.unlink()
        self.assertRaises(verify.InvalidRelease, self.check)

    def test_truncated_manifest(self):
        self.manifest.write_bytes(b"{}")
        self.assertRaises(verify.InvalidRelease, self.check)

    def test_missing_measurements(self):
        (self.root / "clock413.csv").unlink()
        self.assertRaises(verify.InvalidRelease, self.check)

    def test_windows_separator(self):
        # ZipFile converts backslashes to slashes on Windows when writing.
        self.assertRaises(
            verify.InvalidRelease, verify.safe_path, self.root, "x\\y.csv"
        )

    def test_bad_members(self):
        for name in [
            "../escape.csv",
            "/outside.csv",
            "aux.csv",
            "data.py",
            "link:target",
        ]:
            with self.subTest(name=name):
                p = self.root / "invalid.zip"
                with zipfile.ZipFile(p, "w") as z:
                    z.writestr(name, b"1")
                self.assertRaises(
                    verify.InvalidRelease,
                    verify.unpack,
                    p,
                    self.root,
                    {"remaining": 1024, "names": set()},
                )

    def test_expansion_limit(self):
        p = self.root / "small.zip"
        with zipfile.ZipFile(p, "w") as z:
            z.writestr("stars.csv", b"a" * 32)
        self.assertRaises(
            verify.InvalidRelease,
            verify.unpack,
            p,
            self.root,
            {"remaining": 16, "names": set()},
        )

    def test_no_optimization_dependent_checks(self):
        for f in [verify.ROOT / "verify.py", *(verify.ROOT / "analysis").rglob("*.py")]:
            with self.subTest(name=f.name):
                self.assertFalse(
                    any(
                        isinstance(n, ast.Assert)
                        for n in ast.walk(ast.parse(f.read_bytes()))
                    )
                )

    def test_optimized_cli_rejects_changed_copy(self):
        script = (verify.ROOT / "verify.py").read_text(encoding="utf8")
        (self.root / "verify.py").write_text(
            script.replace(verify.INVENTORY_SHA256, self.expected), encoding="utf8"
        )
        cmd = [
            sys.executable,
            "-I",
            "-B",
            "-O",
            str(self.root / "verify.py"),
            "--integrity",
        ]
        before = subprocess.run(cmd, capture_output=True, timeout=30)
        self.assertEqual(before.returncode, 0, before.stderr)
        (self.root / "clock413.csv").write_bytes(b"P_tess\n99.00000000\n")
        after = subprocess.run(cmd, capture_output=True, timeout=30)
        self.assertNotEqual(after.returncode, 0)
        self.assertIn(b"changed file", after.stderr)


class SampleTests(unittest.TestCase):
    def test_unique_ids(self):
        def table(name):
            with (verify.ROOT / "catalog" / name).open(
                encoding="utf-8-sig", newline=""
            ) as f:
                return list(csv.DictReader(f))

        field = table("field-25.csv")
        audit = table("audit.csv")
        reviews = table("review.csv")
        short = table("revisions.csv")
        self.assertEqual(
            [len(z) for z in [field, audit, reviews, short]], [25, 1000, 34, 9]
        )
        ids = {r["Gaia_DR4_ID"] for r in audit}
        self.assertEqual(len(ids), 1000)
        self.assertFalse(ids.intersection(r["Gaia_DR4"] for r in field))
        self.assertEqual(
            {r["TIC"] for r in reviews if r["checked"] == "True"},
            {r["TIC"] for r in short},
        )


if __name__ == "__main__":
    unittest.main()
