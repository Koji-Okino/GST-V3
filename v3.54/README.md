# GST v3.54 — Final preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25239720

Use CPython 3.11+ on Linux or WSL with assertions enabled. The check sets an address-space ceiling of 27,500,000,000 bytes. Tested with NumPy 2.3.5 and SciPy 1.17.0. From a fresh extraction run

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

In another fresh extraction run

    rm results/jump.csv results/values.csv
    python3 -B code/check.py --write > local.log
    diff -u results/run.log local.log
    sha256sum -c SHA256SUMS.txt

The exact section bounds the critical point t using 50 terms of 2 atanh(t/(2-t)) with a geometric upper bound for the tail. The critical value is enclosed by multiplying intervals for 1-t² and -log(1-t). The table jump.csv gives d, (-1)^l d and Gamma(l+1/2)/sqrt(pi) as fractions. Squaring the inner radical in (2) gives a separate recurrence for its r coefficients. The program compares the polynomials after multiplication by sqrt(v-1) at 48 integer values of v. Both sides vanish at v=1 and have degree at most m.

The numerical section uses 96 and 160 Gauss-Legendre nodes per variable. The values.csv columns compare the fixed point and the real inverse integral. The last column is the part from v >= 1. The normalized jump divides (8) by 2i sqrt(pi/x) exp(-x). Direct quadrature uses (2) with v=1+t²/x and r=a exp(-x-t²), 0<=a<=1, 0<=t<=12. These floating-point tests illustrate the formulas and do not certify quadrature errors. The diagnostic comparisons stop on a discrepancy of 2e-12 for the real values or 2e-11 for the normalized jump.

Build paper.tex twice in a separate directory using TeX Live.

    export SOURCE_DATE_EPOCH=1797379200 FORCE_SOURCE_DATE=1
    pdflatex -halt-on-error -jobname=GST_v3.54_EN paper.tex
    pdflatex -halt-on-error -jobname=GST_v3.54_EN paper.tex

Two clean builds matched byte for byte (152141 bytes). The distributed PDF (187319 bytes) matched the build in text and RGB rendering at 100 dpi on all six pages. To compare using PyMuPDF 1.26.6 run

    python3 code/pdf_check.py GST_v3.54_EN.pdf BUILD.pdf

The first SHA-256 in results/pdf_check.json identifies the distributed PDF, the second the build. LOCAL_TEX abbreviates the local font map directory in the second-pass log. PROOF_ja.md gives the Japanese proof. REVIEW.md lists review questions. ZENODO.md contains deposit metadata.
