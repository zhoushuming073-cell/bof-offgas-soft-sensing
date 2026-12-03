"""Prepare verified corrected BOF data and historical H1 caches; never modifies baseline/."""
from __future__ import annotations
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "https://github.com/zhoushuming073-cell/B-APMCM.git"
COMMIT = "f616de9282ca580b4ab53f272dbfa165c38e37e9"
SOURCE_PATH = "data/raw/official/Data.zip"
ARCHIVE_SHA = "cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727"
ARCHIVE_BYTES = 117196772
DEST = ROOT / "data" / "raw" / "Data.zip"
REPLAY = ROOT / "data" / "replay_q3"
BASELINE = ROOT / "baseline" / "q3_integrated_validation"

def check(path, expected, size=None):
    if size is not None and path.stat().st_size != size:
        raise ValueError(f"Unexpected size: {path}")
    with path.open("rb") as f:
        got = hashlib.file_digest(f, "sha256").hexdigest()
    if got != expected:
        raise ValueError(f"SHA256 mismatch: {path}: {got}")

def verify(path):
    check(path, ARCHIVE_SHA, ARCHIVE_BYTES)
    with (ROOT / "research_data" / "manifest.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 10 or len({r["heat"] for r in rows}) != 10:
        raise ValueError("Invalid ten-heat manifest")
    with ZipFile(path) as z:
        names = [n for n in z.namelist() if n.lower().endswith(".xlsb")]
        if len(names) != 10 or z.testzip() is not None:
            raise ValueError("Unexpected workbook count or ZIP CRC failure")
        for row in rows:
            matches = [n for n in names if Path(n).name == row["file"]]
            if len(matches) != 1:
                raise ValueError(f"Workbook missing or duplicated: {row['file']}")
            with z.open(matches[0]) as f:
                got = hashlib.file_digest(f, "sha256").hexdigest()
            if got != row["sha256"]:
                raise ValueError(f"Workbook hash mismatch: {row['file']}")
            print("Verified", row["heat"], got, flush=True)

def fetch():
    # Git LFS object retrieval from the original repository; no credentials embedded.
    with tempfile.TemporaryDirectory(prefix="bof-source-") as tmp:
        checkout = Path(tmp) / "source"
        env = dict(os.environ, GIT_LFS_SKIP_SMUDGE="1")
        def git(*args):
            subprocess.run(["git", "-C", str(checkout), *args], check=True, env=env)
        subprocess.run(["git", "clone", "--filter=blob:none", "--no-checkout", SOURCE, str(checkout)], check=True, env=env)
        git("sparse-checkout", "init", "--no-cone")
        git("sparse-checkout", "set", "/" + SOURCE_PATH)
        git("checkout", "--detach", COMMIT)
        git("lfs", "pull", "--include=" + SOURCE_PATH, "--exclude=")
        path = checkout / SOURCE_PATH
        verify(path)
        DEST.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, DEST)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, help="Local official corrected Data.zip")
    p.add_argument("--fetch", action="store_true", help="Fetch original data from pinned GitHub source with Git LFS")
    p.add_argument("--prepare", action="store_true", help="Build H1 replay caches in a fresh working directory")
    a = p.parse_args()
    if a.archive and a.fetch:
        p.error("Choose either --archive or --fetch")
    if a.archive:
        verify(a.archive)
        DEST.parent.mkdir(parents=True, exist_ok=True)
        if a.archive.resolve() != DEST.resolve():
            shutil.copy2(a.archive, DEST)
    elif a.fetch:
        fetch()
    verify(DEST)
    if a.prepare:
        if REPLAY.exists():
            raise FileExistsError(f"Refusing to overwrite {REPLAY}; move existing cache aside first")
        REPLAY.mkdir(parents=True)
        for name in ("extract.py", "prepare.py", "prepare_h1.py"):
            shutil.copy2(BASELINE / name, REPLAY / name)
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
        for script, args in (("extract.py", ["--archive", str(DEST)]), ("prepare.py", []), ("prepare_h1.py", [])):
            subprocess.run([sys.executable, str(REPLAY / script), *args], cwd=REPLAY, env=env, check=True)
        sys.path.insert(0, str(ROOT))
        from experiments.falsification.common_h1 import verify_required_files
        print(verify_required_files(require_raw=True))
    print("Verified corrected archive; all ten workbook hashes match.", flush=True)

if __name__ == "__main__":
    main()
