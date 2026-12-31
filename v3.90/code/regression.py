"""Check that changing the same claim in both manuscripts cannot bypass the tests."""
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from rebuild import ROOT, PDF

if not __debug__:
    raise RuntimeError("Enable assertions")

with TemporaryDirectory() as tmp:
    base = Path(tmp)
    for name in ("code", "data", "results"):
        shutil.copytree(ROOT / name, base / name)
    for name in ("ZENODO.md", PDF):
        shutil.copy2(ROOT / name, base / name)

    def manuscripts(old="", new=""):
        for name in ("paper.tex", "PROOF_ja.md"):
            body = (ROOT / name).read_text(encoding="utf-8")
            if old:
                assert body.count(old) == 1
                body = body.replace(old, new)
            (base / name).write_text(body, encoding="utf-8")

    def check(script, reject=False):
        run = subprocess.run([sys.executable, "-B", "code/" + script], cwd=base,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if reject:
            assert run.returncode != 0 and b"AssertionError" in run.stderr
        else:
            assert run.returncode == 0, run.stderr

    manuscripts()
    check("documents.py")
    check("verify.py")
    print("Original manuscripts and degree checks accepted.")
    for label, old, new in (
        ("internal degrees", "132&(2,0,2)", "132&(0,2,2)"),
        ("full quintic in (10)", r"F_0\mid P,\qquad X_0Y_0", r"F\mid P,\qquad X_0Y_0"),
        ("exceptional polynomial", "9K(h^2-12h-21)", "9K(h^2-12h+21)"),
        ("resultant order", r"\operatorname{Res}_x(P_\xi,F)",r"\operatorname{Res}_x(F,P_\xi)"),
    ):
        manuscripts(old, new)
        check("documents.py", True)
        print("Rejected matching changes in both sources:", label)
    manuscripts()
    p = base / "code/verify.py"
    original = p.read_text(encoding="utf-8")
    assert original.count("NORMAL4[0]:(2,0,2)") == 1
    p.write_text(original.replace("NORMAL4[0]:(2,0,2)", "NORMAL4[0]:(0,2,2)"), encoding="utf-8")
    check("verify.py", True)
    print("Rejected the old internal-degree assumption in the verifier.")
