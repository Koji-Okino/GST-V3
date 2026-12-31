# GST v3.51 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25215076

Extract to a clean directory on Linux or WSL. Run with CPython 3.11+ and mpmath 1.3.0. The numerical script limits address space to at most 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

Use --write on a working copy to regenerate both CSVs. The script checks rational products for n=1..25, d=1..n and every admissible local run. It compares exact path sums with a recursion on (i,j,previous dimension) for n=1..6, d=1..5. The weights are from GST v3.48. The square product and the one-column identity supply consistency checks.

results/grids.csv uses exact integer counts followed by 50-digit arithmetic for the normalized residual. The last two columns give the two scaled widths. results/profile.csv gives limiting values, not observed counts. The two evaluations of kappa use quadrature and the beta function. Decimal rounding is uncertified.

Build paper.tex twice in a clean directory with the same TeX installation after exporting SOURCE_DATE_EPOCH=1797379200 and FORCE_SOURCE_DATE=1.

    pdflatex -jobname=GST_v3.51_EN paper.tex

results/tex_build.log records pass two. Two clean builds yielded identical PDFs (169761 bytes). The archived copy was retrieved after storage (206085 bytes). results/pdf_check.json compares the distributed PDF with the second build using extracted text and 100 dpi RGB rendering for every page (PyMuPDF 1.26.6).

    python3 code/pdf_check.py GST_v3.51_EN.pdf BUILD.pdf

To test regeneration, use a separate copy of the extracted archive and run

    python3 -B code/check.py --write > regenerated.log
    diff -u results/run.log regenerated.log
    sha256sum -c SHA256SUMS.txt

PROOF_ja.md contains the Japanese proof. REVIEW.md lists review questions and ZENODO.md contains deposit metadata.

The strip eigenvalue checks use 50-digit arithmetic. The balanced-word checks use exact fractions. The three Psi(1) grid evaluations use binary floating point. The discretization bound in Section 8 assumes exact arithmetic and excludes roundoff. Small last-digit differences in the log may depend on the math library. The program is a finite consistency check. It does not prove the limits.
