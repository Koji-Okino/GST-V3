# GST v3.50 — Final preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25198545

Extract to a clean directory on Linux or WSL. Run with CPython 3.11+ and mpmath 1.3.0. The numerical script limits address space to at most 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

Use --write on a working copy to regenerate both CSVs. The script checks rational products for n=1..25, d=1..n and every admissible local run. It compares exact path sums with a recursion on (i,j,previous dimension) for n=1..6, d=1..5. The weights are from GST v3.48. The square product and the one-column identity supply consistency checks.

results/grids.csv uses exact integer counts followed by 50-digit arithmetic. The last column evaluates the limiting formula at the actual finite gap. results/profile.csv gives limiting values, not observed counts. The two evaluations of kappa use quadrature and the beta function. Decimal rounding is uncertified.

Build paper.tex twice in a clean directory with the same TeX installation after exporting SOURCE_DATE_EPOCH=1797379200 and FORCE_SOURCE_DATE=1.

    pdflatex -jobname=GST_v3.50_final_EN paper.tex

results/tex_build.log records pass two for the original 153993-byte build. A separate clean build gave the same hash. Library storage re-encoded the PDF to 188453 bytes. The archive includes the retrieved PDF. results/pdf_check.json gives hashes in retrieved/build order, with text and 100 dpi RGB comparisons using PyMuPDF 1.26.6.

    python3 code/pdf_check.py GST_v3.50_final_EN.pdf BUILD.pdf

PROOF_ja.md contains the Japanese proof. REVIEW.md lists review questions and the two clarifications and ZENODO.md contains deposit metadata.
