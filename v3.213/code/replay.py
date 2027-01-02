"""Verify the v3.213 final distribution and reproduce all nine transcripts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from zipfile import ZipFile

BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))

PDF = "GST_v3.213_EN.pdf"
MANIFEST = "SHA256SUMS.txt"
GROUPS = (
    ("sign213",),
    ("top213",),
    ("strict213",),
    ("cluster213", "stable213", "audit213", "cross213", "documents", "tamper213"),
)
SCRIPTS = sum(GROUPS, ())


def snapshot():
    return {p.relative_to(BASE).as_posix(): p.read_bytes()
            for p in BASE.rglob("*") if p.is_file()}


def inventory(files):
    names = {PDF, MANIFEST, "README.md", "ZENODO.md", "PROOF_ja.md", "paper.tex"}
    names.update("code/" + name + ".py" for name in SCRIPTS + ("limit", "replay", "bands212"))
    names.add("code/relation213.json")
    names.update("results/" + name + ".log" for name in SCRIPTS)
    assert len(names) == 28 and set(files) == names, sorted(set(files) ^ names)
    entries = [sha256(files[name]).hexdigest() + "  " + name + "\n"
               for name in sorted(names) if name != MANIFEST]
    assert len(entries) == 27 and files[MANIFEST] == "".join(entries).encode("ascii"), (
        "Manifest mismatch")


def compare_archive(path, files):
    with ZipFile(path) as archive:
        assert sorted(archive.namelist()) == sorted(files), "ZIP inventory mismatch"
        for item in archive.infolist():
            expected = files[item.filename]
            assert item.file_size == len(expected) and archive.read(item) == expected, (
                "ZIP mismatch in " + item.filename)


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False, description=__doc__)
    parser.add_argument("--full", action="store_true", help="Run all nine checks (default).")
    parser.add_argument("--archive", type=Path, help="Compare the full tree with this ZIP.")
    args = parser.parse_args()
    workers = os.environ.get("GST_STREAMS", "4")
    if workers not in ("1", "2", "3", "4"):
        parser.error("GST_STREAMS must be between 1 and 4")

    files = snapshot()
    inventory(files)
    print("Manifest OK", len(files) - 1, "digests", flush=True)
    if args.archive is not None:
        compare_archive(args.archive, files)
        print("Archive OK", len(files), "members", flush=True)

    # Keep relative search paths valid after switching the child working directory.
    env = {**os.environ, "PYTHONUTF8": "1"}
    paths = [os.path.abspath(p) for p in env.pop("PYTHONPATH", "").split(os.pathsep) if p]
    if paths:
        env["PYTHONPATH"] = os.pathsep.join(paths)

    def series(names):
        for name in names:
            command = [sys.executable, "-B", str(BASE / "code" / (name + ".py"))]
            data = subprocess.check_output(command, cwd=BASE, env=env)
            assert data.replace(b"\r\n", b"\n") == files["results/" + name + ".log"], (
                name + " transcript mismatch")
            print("PASS", name, flush=True)

    # At most one child runs per group. All groups only read the release.
    with ThreadPoolExecutor(max_workers=int(workers)) as pool:
        jobs = [pool.submit(series, group) for group in GROUPS]
        for job in jobs:
            job.result()
    assert snapshot() == files, "Files changed during replay"
    print("All 9 checks passed.")


if __name__ == "__main__":
    main()
