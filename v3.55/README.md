# GST v3.55 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25239745

Use Python 3.11+ on Linux or WSL with assertions enabled. The program limits address space to 27,500,000,000 bytes. Tested with SymPy 1.14.0 and mpmath 1.3.0. Run from a fresh extraction.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

To regenerate in another extraction run

    rm results/*.csv
    python3 -B code/check.py --write > local.log
    diff -u results/run.log local.log
    sha256sum -c SHA256SUMS.txt

The exact part checks Gaussian moments, the polynomial derivative implied by (5), and both offsets. The diagnostic part uses the inverse integral of Section 5 and the finite coefficient formula of v3.53. In ratios.csv the last column is x times the signed ratio minus its leading approximation, with the subtraction performed before multiplication. The code compares 48 and 67 decimal digits of working precision at twelve inputs, then checks five rounded values from v3.54. It uses 58 digits for the full transition roots and 100 for the first mode alone via erfi. In full.csv and model.csv the target is 0 for a zero and 0.5 for a switch. Displacement is measured from N + target − 1/6. Numerical checks do not bound integration errors.

Build paper.tex twice in a clean directory with TeX Live.

    export SOURCE_DATE_EPOCH=1797379200 FORCE_SOURCE_DATE=1
    pdflatex -halt-on-error -jobname=GST_v3.55_EN paper.tex
    pdflatex -halt-on-error -jobname=GST_v3.55_EN paper.tex

Compare the distributed file to a clean build with PyMuPDF 1.26.6.

    python3 code/pdf_check.py GST_v3.55_EN.pdf BUILD.pdf

The JSON records both hashes and six pages of text and RGB hashes at 100 dpi. LOCAL_TEX abbreviates the local map directory in the build log. PROOF_ja.md contains the Japanese proof. REVIEW.md lists review questions. ZENODO.md contains the publication metadata.

The standalone PDF and the archived PDF are byte-identical. The first hash in results/pdf_check.json identifies that file. The second identifies the clean TeX build before Library processing. Compare text and rendered pages across these two versions.
