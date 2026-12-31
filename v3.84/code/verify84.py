"""Replay the five checks and verify an extracted GST v3.84 distribution.

Use -B so that no bytecode cache is written to the extracted folder.
Without --record the release manifest and saved replay log are required.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from rebuild import ROOT, PDF, digest  # process memory ceiling, inherited by subprocesses
from pdf_check import require

MANIFEST = "SHA256SUMS.txt"
REPORT = "results/roundtrip.log"
CHECKS = ("structure84", "conic84", "moments84", "examples84", "doc84")
CORE = sorted([PDF, "paper.tex", "PROOF_ja.md", "README.md", "REVIEW.md", "ZENODO.md",
               "results/pdf_check.json", "results/tex_build_A.log", "results/tex_build_B.log"]
              + [f"code/{x}.py" for x in (*CHECKS, "rebuild", "pdf_check", "verify84")]
              + [f"results/{x}.log" for x in CHECKS])


def run(script, *args):
    return subprocess.check_output([sys.executable, "-B", str(ROOT / "code" / script), *args],
                                   cwd=ROOT)


def check_tables():
    tex = (ROOT / "paper.tex").read_text(encoding="utf-8")
    ja = (ROOT / "PROOF_ja.md").read_text(encoding="utf-8")
    rows = tex.split(r"\toprule")[1].split(r"\bottomrule")[0].splitlines()
    numbers = lambda cells: [int(re.sub(r"\D", "", cell)) for cell in cells]
    en_rows = [numbers(row.split("&")[1:]) for row in rows if "&" in row]
    ja_rows = [numbers(row.split("|")[2:-1]) for row in ja.splitlines()
               if row.startswith("|") and "---" not in row]
    ns = [61, 183, 600, 3000]
    require(all((7*n-1)//3 == (142*n-1)//61 for n in range(1, 61))
            and (7*61-1)//3 == 142 and (142*61-1)//61 == 141,
            "First strict integer improvement mismatch")
    target = [ns, [(7*n-1)//3 for n in ns], [(142*n-1)//61 for n in ns]]
    require(en_rows == ja_rows == target, "Table or degree arithmetic mismatch")
    require(Fraction(7, 3)-Fraction(142, 61) == Fraction(1, 183), "Coefficient mismatch")


def replay():
    import fitz
    import sympy
    lines = ["GST v3.84 | Checks on the distributed files",
             f"Python {platform.python_version()} | SymPy {sympy.__version__} | "
             f"PyMuPDF {fitz.VersionBind} | MuPDF {fitz.VersionFitz}",
             "Source SHA-256  " + digest(ROOT / "paper.tex"),
             "PDF SHA-256  " + digest(ROOT / PDF)]
    for name in CHECKS:
        data = run(name + ".py")
        require(data == (ROOT / "results" / (name + ".log")).read_bytes(),
                "Different output for " + name)
        lines.append(f"{name} matched | stdout SHA-256  " + sha256(data).hexdigest())
    check_tables()
    lines.append("Bilingual table and degree arithmetic  4/4 | First improvement at n = 61")
    lines.append("Uniform coefficient decrease  1/183")
    lines.append(run("pdf_check.py").decode("utf-8").strip())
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
