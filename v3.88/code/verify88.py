"""Replay the degree-nine calculations and verify the extracted preprint distribution.

Run with python3 -B. The default mode checks the manifest and the replay log.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from rebuild import ROOT, PDF, digest  # children inherit the address-space ceiling
from pdf_check import require

MANIFEST = "SHA256SUMS.txt"
REPORT = "results/roundtrip.log"
PYTHON = {"profiles88": "profiles.txt", "singleton88": "singleton.log",
          "other_checks": "other.log", "summary88": "summary.log", "doc88": "doc88.log"}
CPP = {"direct88": "direct.txt", "orders88": "orders.txt", "audit88": "audit.txt"}
CORE = sorted([PDF, "paper.tex", "PROOF_ja.md", "README.md", "REVIEW.md", "ZENODO.md",
               "results/pdf_check.json", "results/tex_build_A.log", "results/tex_build_B.log",
               "results/candidates.txt"]
              + [f"code/{x}.py" for x in (*PYTHON, "rebuild", "pdf_check", "verify88")]
              + [f"code/{x}.cpp" for x in CPP]
              + [f"results/{x}" for x in (*PYTHON.values(), *CPP.values())])


def run(name, *args):
    return subprocess.check_output([sys.executable, "-B", str(ROOT/"code"/name), *args], cwd=ROOT)


def replay():
    import fitz
    import sympy
    lines = ["GST v3.88 preprint | Calculations and document checks",
             f"Python {platform.python_version()} | SymPy {sympy.__version__} | "
             f"PyMuPDF {fitz.VersionBind} | MuPDF {fitz.VersionFitz}",
             "Source SHA-256  " + digest(ROOT/"paper.tex"),
             "PDF SHA-256  " + digest(ROOT/PDF)]

    def match(name, filename, data):
        require(data == (ROOT/"results"/filename).read_bytes(), "Output mismatch for " + name)
        lines.append(f"{name} matched | stdout SHA-256  " + sha256(data).hexdigest())

    for name, filename in PYTHON.items():
        data = run(name+".py")
        match(name, filename, data)
        if name == "profiles88":
            profiles = [s.split() for s in data.splitlines()]
    rows = [p for p, q, status in profiles if status == b"orders"]
    require(len(profiles) == 180 and len(rows) == 63, "Counts of profiles")
    with tempfile.TemporaryDirectory() as work:
        for name, filename in CPP.items():
            exe = Path(work)/name
            subprocess.run(["c++", "-O3", "-std=c++17", str(ROOT/"code"/(name+".cpp")),
                            "-o", str(exe)], check=True)
            stdin = b"".join(p+b"\n" for p in rows) if name == "orders88" else b""
            data = subprocess.check_output([str(exe)], input=stdin)
            match(name, filename, data)
            if name == "direct88":
                require(data == b"".join(p+b" "+q+b"\n" for p,q,_ in profiles), "Direct enumeration")
            elif name == "orders88":
                orders = [s.split() for s in data.splitlines()]
                require([r[0] for r in orders] == rows, "Word search inputs")
                audit = [[p,b,n] for p,b,_,n in orders if p[:5] == b"11111"]
            else:
                require(len(audit) == 3 and audit == [s.split() for s in data.splitlines()],
                        "Direct count of invisible visits")
    lines.extend(["Direct enumeration | 180 profiles and residual vectors agree",
                  "Signed words | 63 profiles checked, both algorithms agree on the three d=5 rows",
                  "After the algebraic exclusions | 54 candidate profiles, 725978 signed words",
                  run("pdf_check.py").decode("utf-8").strip()])
    return ("\n".join(lines) + "\n").encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="compare every ZIP entry to the extracted files")
    parser.add_argument("--standalone", type=Path, help="compare an external PDF to the enclosed one")
    parser.add_argument("--rebuild", action="store_true", help="run two two-pass pdfLaTeX builds")
    parser.add_argument("--record", action="store_true", help="maintainer mode, print the replay log")
    args = parser.parse_args()
    if args.record:
        require(not (args.archive or args.standalone or args.rebuild), "Use --record alone")
        sys.stdout.buffer.write(replay())
        return
    items = sorted(CORE + [REPORT])
    manifest = "".join(f"{digest(ROOT / n)}  {n}\n" for n in items).encode("utf-8")
    require(manifest == (ROOT / MANIFEST).read_bytes(), "Manifest mismatch")
    print(f"SHA-256 manifest matches all {len(items)} listed files.")
    if args.archive:
        with ZipFile(args.archive) as z:
            require(sorted(z.namelist()) == sorted(items+[MANIFEST]), "Unexpected ZIP inventory")
            for entry in z.infolist():
                path = ROOT / entry.filename
                require(entry.file_size == path.stat().st_size and z.read(entry) == path.read_bytes(),
                        "ZIP mismatch for " + entry.filename)
            print(f"CRC and byte comparison passed for all {len(items)+1} ZIP entries.")
    if args.standalone:
        require(args.standalone.read_bytes() == (ROOT / PDF).read_bytes(), "Standalone PDF mismatch")
        print("The standalone and enclosed PDFs match byte for byte.")
    observed = replay()
    saved = (ROOT / REPORT).read_bytes()
    if observed != saved:
        print(observed.decode("utf-8"))
        raise SystemExit("Replay log differs. Check versions against results/roundtrip.log.")
    print(observed.decode("utf-8"), end="")
    if args.rebuild:
        with tempfile.TemporaryDirectory() as temp:
            builds = Path(temp) / "builds"
            print(run("rebuild.py", builds).decode("utf-8"), end="")
            print(run("pdf_check.py", builds).decode("utf-8"), end="")


if __name__ == "__main__":
    main()
