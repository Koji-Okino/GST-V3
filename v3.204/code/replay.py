"""Rebuild all transcripts from a clean extraction of the v3.204 package."""
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
import subprocess
import sys
from zipfile import ZipFile


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--full", action="store_true", help="Run all fifteen checks (default).")
    parser.add_argument("--archive", type=Path, help="Compare the full tree with this ZIP.")
    args = parser.parse_args()
    common = run_path(str(BASE / "code/documents.py"))
    files = common["snapshot"]()
    common["inventory"](files)
    print("Manifest OK", len(files) - 1, "digests", flush=True)
    if args.archive is not None:
        with ZipFile(args.archive) as z:
            assert sorted(z.namelist()) == sorted(files), "ZIP inventory mismatch"
            for name, data in files.items():
                assert z.read(name) == data, "ZIP mismatch in " + name
        print("Archive OK", len(files), "members", flush=True)

    # Resolve nonempty relative paths before changing the child working directory.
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

    groups = [
        ["nodes204","kill204","directkill","cert_tail","cross_kill","cert_inner"],
        ["early204","top204","transverse204","tail204","cross_tail",
         "laurent204","stable204","documents","tamper204"],
    ]
    assert sorted(sum(groups, [])) == sorted(common["SCRIPTS"])
    workers = int(os.environ.get("GST_STREAMS", "2"))
    if workers not in (1, 2):
        parser.error("GST_STREAMS must be 1 or 2")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(series, group) for group in groups]
        for job in jobs:
            job.result()
    assert common["snapshot"]() == files, "Files changed during replay"
    print("All 15 checks passed.")


if __name__ == "__main__":
    main()
