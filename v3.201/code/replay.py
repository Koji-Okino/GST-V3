"""Run from a clean extraction in a trusted Python environment."""

from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, sys, subprocess, os
from zipfile import ZipFile

if not __debug__:
    raise RuntimeError("Assertions required")
base = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--full", action="store_true", help="Run all eleven checks (default).")
parser.add_argument("--archive", type=Path, help="Also compare all files with this ZIP.")
args = parser.parse_args()
files = {
    p.relative_to(base).as_posix(): p.read_bytes() for p in base.rglob("*") if p.is_file()
}
run_path(str(base/"code"/"integrity201.py"))["inventory"](files)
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
from concurrent.futures import ThreadPoolExecutor, as_completed

def check(script):
    data=subprocess.check_output([sys.executable,"-B",str(base/"code"/(script+".py"))],
                                 cwd=base,env=env)
    assert data.replace(b"\r\n",b"\n")==files["results/"+script+".log"],script+" log mismatch"
    return script

groups=[
    ["simultaneous201"],
    ["documents","tamper201","universal201","derivative201","depth201",
     "small201","orbits201","alternating201","restrict201","border201"]
]
scripts=sum(groups,[])
assert len(scripts)==11 and {Path(x).stem for x in files if x.endswith(".log")}==set(scripts)
def series(group):
    for item in group:
        print("PASS",check(item),flush=True)
workers=int(os.environ.get("GST_STREAMS","2"))
if not 1<=workers<=2:raise ValueError("Choose 1 to 2 streams.")
with ThreadPoolExecutor(max_workers=workers) as pool:
    for job in as_completed([pool.submit(series,group) for group in groups]):
        job.result()
after={p.relative_to(base).as_posix():p.read_bytes() for p in base.rglob("*") if p.is_file()}
assert after == files, "files changed during verification"
print("All 11 checks passed.")
