# GST v3.53 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25239665

Use CPython 3.11+ on Linux or WSL with assertions enabled. The mathematical check uses only the standard library and limits virtual address space to 27,500,000,000 bytes. In a clean extraction run

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

In a second clean extraction, regenerate both output tables with

    rm results/intervals.csv results/modes.csv
    python3 -B code/check.py --write > regenerated.log
    diff -u results/run.log regenerated.log
    sha256sum -c SHA256SUMS.txt

The input results/v352.csv is the unchanged coefficient table from GST v3.52. It is used only for a regression check. The rational bounds do not depend on its contents. The proof uses the comparisons in Section 4. The log prints selected LOWER endpoints rounded for display. They are not estimates at the printed precision. All comparisons use fractions.

results/intervals.csv gives lower and upper rational bounds for R_k and A_(k+1)/A_k through k=26. The code computes R_27 bounds for the last ratio too. results/modes.csv gives the coefficients of D^(2l-1) for modes m=1,...,16. The constant term in D is omitted. A separate recurrence for the inverse from v3.52 checks all 432 positive-degree coefficients in the tested rectangle.

Build paper.tex twice with TeX Live in a clean directory.

    export SOURCE_DATE_EPOCH=1797379200 FORCE_SOURCE_DATE=1
    pdflatex -halt-on-error -jobname=GST_v3.53_EN paper.tex
    pdflatex -halt-on-error -jobname=GST_v3.53_EN paper.tex

Two clean builds produced identical files (162273 bytes). The distributed PDF (197475 bytes) matches all six pages in text and RGB at 100 dpi. The first SHA-256 value in results/pdf_check.json identifies the distributed file and the second identifies the build. The local map directory in the build log is abbreviated as LOCAL_TEX. To compare with PyMuPDF 1.26.6 use

    python3 code/pdf_check.py GST_v3.53_EN.pdf BUILD.pdf

The results directory includes the second-pass output, page hashes and run log. PROOF_ja.md supplies the Japanese proof. REVIEW.md is the review checklist. ZENODO.md contains deposit metadata.
