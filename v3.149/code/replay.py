"""Recompute the selected certificates and compare each complete log."""

import limit
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess, sys

root = Path(__file__).resolve().parents[1]
standard = ("scale149", "singleton149", "pair149", "even149", "documents", "pdf_check")
supplement = (
    "alternate_scale149",
    "fields149",
    "alternate149",
    "pair_interp149",
    "tensor149",
)
groups = {
    "standard": standard,
    "supplement": supplement,
    "full": (
        "scale149",
        "alternate_scale149",
        "singleton149",
        "fields149",
        "pair149",
        "alternate149",
        "even149",
        "documents",
        "pdf_check",
        "pair_interp149",
        "tensor149",
    ),
}
assert sorted(groups["full"]) == sorted(standard + supplement)


def check(name):
    expected = (root / "results" / (name + ".log")).read_bytes()
    cmd = [sys.executable, "-B", str(root / "code" / (name + ".py"))]
    actual = subprocess.check_output(cmd, cwd=root)
    assert actual.replace(b"\r\n", b"\n") == expected.replace(b"\r\n", b"\n"), name
    return name


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    opts = parser.add_mutually_exclusive_group()
    for mode in groups:
        opts.add_argument("--" + mode, action="store_const", const=mode, dest="mode")
    parser.add_argument("--serial", action="store_true", help="run one check at a time")
    args = parser.parse_args()
    names = groups[args.mode or "standard"]
    with ThreadPoolExecutor(max_workers=1 if args.serial else 2) as pool:
        tasks = [pool.submit(check, n) for n in names]
        for task in as_completed(tasks):
            print(task.result(), "OK", flush=True)
    print("All", len(names), "selected logs match.")
