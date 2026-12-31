"""Run two independent two-pass pdfLaTeX builds in a new directory."""
import hashlib
import os
from pathlib import Path
import resource
import shlex
import subprocess
import sys

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS, (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))

ROOT = Path(__file__).resolve().parents[1]
JOB = "GST_v3.92_EN"
PDF = JOB + ".pdf"
SETTINGS = dict(SOURCE_DATE_EPOCH="1797724800", FORCE_SOURCE_DATE="1", TZ="UTC")
COMMAND = ["pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
           "-halt-on-error", "-jobname=" + JOB, "paper.tex"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(base, label):
    work = base / label
    work.mkdir()
    source = work / "paper.tex"
    source.write_bytes((ROOT / "paper.tex").read_bytes())
    output = work / PDF
    with (base / f"tex_build_{label}.log").open("wb") as log:
        def line(s):
            log.write((s + "\n").encode("utf-8"))
        line(f"Clean build {label}")
        line("Source SHA-256: " + digest(source))
        line("Environment: " + " ".join(f"{k}={v}" for k, v in SETTINGS.items()))
        for n in (1, 2):
            line(f"Pass {n}/2: " + shlex.join(COMMAND))
            proc = subprocess.run(COMMAND, cwd=work, env={**os.environ, **SETTINGS},
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            log.write(proc.stdout.replace(os.fsencode(os.environ.get("TEXMFVAR") or
                                                        "/__no_match__"), b"TEXMFVAR"))
            line(f"Pass {n} exit: {proc.returncode}")
            proc.check_returncode()
            if b"Overfull" in proc.stdout or b"Missing character:" in proc.stdout:
                raise RuntimeError("Typesetting issue in build " + label)
            line(f"Pass {n} PDF SHA-256: " + digest(output))
        line("Output file: " + PDF)
        line("Output bytes: " + str(output.stat().st_size))
        line("Output SHA-256: " + digest(output))
    print(label, digest(output), output)
    return output


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -B code/rebuild.py NEW_DIRECTORY")
    root = Path(sys.argv[1]).resolve()
    root.mkdir()
    a, b = (build(root, name) for name in ("A", "B"))
    if a.read_bytes() != b.read_bytes():
        raise SystemExit("Builds A and B differ")
    print("Builds A and B are byte-identical.")
