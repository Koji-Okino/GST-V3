# GST v3.52 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25239607

Use a clean extraction on Linux or WSL with CPython 3.11+ and mpmath 1.3.0. The script caps its virtual address space at 27,500,000,000 bytes. Keep assertions enabled.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

To regenerate in another extracted copy, run

    python3 -B code/check.py --write > regenerated.log
    diff -u results/run.log regenerated.log
    sha256sum -c SHA256SUMS.txt

The proof of the numerical interval uses exact fractions, including the residual and tail inequalities. Floating point only suggests rational trial points for this step. The reference profile uses 40 decimal digits and Newton iteration from zero for p-K(p), with residual below 1e-34. On five panels in z (endpoints 0, 1/16, 1/8, 1/4, 1/2, 1), the 32- and 48-node Gauss–Legendre results must agree within 1e-18 in absolute value and round identically to 12 significant digits for both reported quantities. Direct height bisection and fixed-point iteration in binary floating point each check the 48-node result within 1e-14. These comparisons are numerical diagnostics. Only Section 5 certifies rounding.

results/profile.csv stores s, Psi and the scaled remainder in Section 6. The read-only check compares the two numeric output columns with relative tolerance 2e-12 and checks the header, row count and scale labels exactly. The coefficient CSV is checked byte for byte. It gives the coefficient of s^(-2k) as multiplier times zeta(zeta_argument) plus rational_offset using exact arithmetic. The final checksum command after regeneration tests byte reproducibility on the build platform. If only the profile hash differs elsewhere, run the read-only test against an untouched extraction to check numerical agreement.

Build paper.tex twice in a clean directory with TeX Live and the indicated job name.

    export SOURCE_DATE_EPOCH=1797379200 FORCE_SOURCE_DATE=1
    pdflatex -jobname=GST_v3.52_EN paper.tex
    pdflatex -jobname=GST_v3.52_EN paper.tex

results/tex_build.log records the second pass. The two clean builds agreed byte for byte (161209 bytes). The distributed PDF is the stored copy (196240 bytes). Its text and rendered pages match the build. Compare the archive PDF with a separate build using PyMuPDF 1.26.6.

    python3 code/pdf_check.py GST_v3.52_EN.pdf BUILD.pdf

results/pdf_check.json records the stored and built PDF hashes and page text and RGB hashes at 100 dpi. PROOF_ja.md gives the Japanese proof. REVIEW.md records changes and the verification checklist. ZENODO.md contains deposit metadata. The sole prior input for the grid interpretation is GST v3.51.
