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
parser.add_argument("--full", action="store_true", help="Run all fifteen checks (default).")
parser.add_argument("--archive", type=Path, help="Also compare all files with this ZIP.")
args = parser.parse_args()
files = {
    p.relative_to(base).as_posix(): p.read_bytes() for p in base.rglob("*") if p.is_file()
}
run_path(str(base/"code"/"integrity194.py"))["inventory"](files)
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

from tempfile import TemporaryDirectory
import platform

def check(script):
    if script in ("center194","shift194"):
        with TemporaryDirectory() as folder:
            exe=Path(folder)/(script+(".exe" if os.name=="nt" else ""))
            flags=["-std=c++17","-O3"]
            if platform.machine().lower() in ("x86_64","amd64") and not os.environ.get("GST_PORTABLE"):
                flags.append("-march=native")
            subprocess.run([env.get("CXX","g++"),*flags,str(base/"code"/(script+".cpp")),"-o",str(exe)],
                           check=True,cwd=folder,env=env)
            data=subprocess.check_output([str(exe)],input=files["data/ranks194.tsv"],cwd=folder,env=env)
    else:
        data=subprocess.check_output([sys.executable,"-B",str(base/"code"/(script+".py"))],
                                     cwd=base,env=env)
    assert data.replace(b"\r\n",b"\n")==files["results/"+script+".log"],script+" log mismatch"
    return script

scripts=["center194","shift194","inverse194","mixed_bound","expand","bounds","groupcheck",
         "profiles194","equality","chains194","stars194","real194","minors","documents","tamper194"]
assert len(scripts)==15 and {Path(x).stem for x in files if x.endswith(".log")}==set(scripts)
with ThreadPoolExecutor(max_workers=3) as workers:
    for job in as_completed([workers.submit(check,name) for name in scripts]):
        print("PASS",job.result(),flush=True)
print("All 15 checks passed.")
