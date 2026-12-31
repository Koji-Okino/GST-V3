"""Replay the four checks and verify an extracted GST v3.83 distribution.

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
CHECKS = ("degrees83", "local83", "transform83", "doc83")
CORE = sorted([PDF, "paper.tex", "PROOF_ja.md", "README.md", "REVIEW.md", "ZENODO.md",
               "results/pdf_check.json", "results/tex_build_A.log", "results/tex_build_B.log"]
              + [f"code/{x}.py" for x in (*CHECKS, "rebuild", "pdf_check", "verify83")]
              + [f"results/{x}.log" for x in CHECKS])


def run(script, *args):
    return subprocess.check_output([sys.executable, "-B", str(ROOT / "code" / script), *args],
                                   cwd=ROOT)


def check_tables():
    def clean(s):
        return re.sub(r"[\s$\\]", "", s)
    tex = (ROOT / "paper.tex").read_text(encoding="utf-8")
    ja = (ROOT / "PROOF_ja.md").read_text(encoding="utf-8")
    tab = tex.split(r"\midrule")[1].split(r"\bottomrule")[0]
    en_rows = [[clean(x) for x in row.split("&")] for row in tab.splitlines() if row.strip()]
    ja_rows = [[clean(x).strip("()") if j != 1 else clean(x)
                for j, x in enumerate(row.strip("|").split("|"))]
               for row in ja.splitlines() if re.match(r"^\|\s*\d+\s*\|", row)]
    require(len(en_rows) == 5 and en_rows == ja_rows, "Table transcription mismatch")
    for n, group, a, e, upper, lower in en_rows:
        n, a = int(n), int(a)
        alpha = list(map(int, group.strip("()").split(",")))
        require(len(alpha) == 5 and all(x > 0 for x in alpha)
                and a in alpha and 3*sum(alpha) == n, "Bad profile")
        m = n // 3
        require((int(e), Fraction(upper), Fraction(lower)) ==
                (3*(m-a), m-3*a-2, Fraction(4*m, 3)-3*a), "Bad table value")
    for src, formula in [(tex, r"$E_i=3(m-\alpha_i)>0$"), (ja, r"\(E_i=3(m-\alpha_i)>0\)")]:
        between = src.split(r"\tag{18}")[1].split(r"\tag{19}")[0]
        require(r"\alpha_i<m" in between and formula in between, "Missing positivity step")


def replay():
    import fitz
    import sympy
    lines = ["GST v3.83 | Checks on the distributed files",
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
    lines.append("Bilingual table and degree arithmetic  5/5")
    lines.append("Positivity argument after (18) in both sources  2/2")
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
