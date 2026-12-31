# GST v3.49 — Final preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25198520

Extract into an empty directory on Linux or WSL. Run from the package root using CPython 3.11+ with assertions enabled and mpmath 1.3.0. The check sets the address space limit to at most 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

Use --write on a working copy to regenerate both CSV files. Comparisons are bytewise. Floating-point library differences can affect final digits. The computations are diagnostics. The proof does not depend on numeric estimates.

coefficients.csv gives H(1/lambda) and lambda times H. At infinity only H(0) is listed. The two quadratures use 38 decimal digits of working precision. Local checks range over 1 <= n <= 15, n < m <= 25, 0 <= s < n, s < j <= s+m-n and s < t <= min(n,j). The comparisons use floating-point logarithms of exact binomial integers.

paths.csv gives costs of single constructed paths at m = 2n. K is the cube root of n. The first cost is U and the second is V. The last column bounds the omitted E/(mK) analytically before rounding. The mesh uses binary64 arithmetic. For the same integer paths, the program checks agreement to eight decimal places at 40 and 50 decimal digits, rounding totals separately. It integrates D on constant heights using a primitive and evaluates log Q via log gamma. It does not enumerate all paths or evaluate M. The path experiment keeps delta fixed and approximates the interior density. The proof takes a second limit in delta.

Build paper.tex twice in a clean directory with pdflatex -jobname=GST_v3.49_final_EN paper.tex. Compare with the distributed PDF using PyMuPDF 1.26.6.

    python3 code/pdf_check.py BUILD.pdf GST_v3.49_final_EN.pdf

results/tex_build.log records the second pass for the original TeX output (151602 bytes). Library storage re-encoded the PDF (185628 bytes). The package contains the retrieved file. results/pdf_check.json compares the retrieved PDF with a clean build by extracted text and 100 dpi RGB samples. For reproducible builds use the same TeX installation, export SOURCE_DATE_EPOCH=1797379200 and FORCE_SOURCE_DATE=1, and run both passes in the directory containing paper.tex. results/pdf_check.json also gives the SHA-256 hashes of the retrieved file followed by the clean TeX build.

PROOF_ja.md contains the Japanese proof. REVIEW.md lists the checks. ZENODO.md contains deposit metadata.
