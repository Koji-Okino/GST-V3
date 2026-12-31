"""Run from a clean extraction in a trusted Python environment."""

from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, sys, subprocess, os
from hashlib import sha256
from zipfile import ZipFile

if not __debug__:
    raise RuntimeError("Assertions required")
base = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--full", action="store_true", help="Run all fourteen checks (default).")
parser.add_argument("--archive", type=Path, help="Also compare all files with this ZIP.")
args = parser.parse_args()
files = {
    p.relative_to(base).as_posix(): p.read_bytes() for p in base.rglob("*") if p.is_file()
}
manifest = "SHA256SUMS.txt"
assert files[manifest].decode() == "".join(
    sha256(files[n]).hexdigest() + "  " + n + "\n" for n in sorted(files) if n != manifest
)
assert len(files) == 42
if args.archive:
    with ZipFile(args.archive) as z:
        assert sorted(z.namelist()) == sorted(files)
        for n, data in files.items():
            assert z.read(n) == data
print("Manifest OK", len(files) - 1, "digests", flush=True)
# Keep user-provided dependency paths even when the children change directory.
# Skip empty entries so safe-path mode never adds the working directory implicitly.
paths = []
paths.extend(
    os.path.abspath(p) for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p
)
env = {**os.environ, "PYTHONUTF8": "1"}
if paths:
    env["PYTHONPATH"] = os.pathsep.join(paths)
else:
    env.pop("PYTHONPATH", None)
from concurrent.futures import ThreadPoolExecutor

def check(script):
    data = subprocess.check_output(
        [sys.executable, "-B", str(base / "code" / (script + ".py"))],
        cwd=base,
        env=env,
    )
    assert data.replace(b"\r\n", b"\n") == files["results/" + script + ".log"], script
    return script

scripts = [
    "quotient186","cross186","exception186","mixed186",
    "pure186","checkpure186","boundary186","cubic186",
    "extra186","kernels186","pairing186","specialize186","graphcheck186","documents",
]
with ThreadPoolExecutor(max_workers=2) as workers:
    for script in workers.map(check,scripts):
        print(script,"OK",flush=True)
