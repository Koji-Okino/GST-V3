# GST v3.47 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25194705

Extract to an empty directory on GNU/Linux or WSL. Use CPython 3.11+ with assertions enabled. The calculation limits address space to 27,500,000,000 bytes or a lower existing limit.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

The default run compares both CSV files in memory. Use --write in a working copy to regenerate them. counts.csv contains exact counts and the reduced fraction Z_n/2^n for n = 1 through 10. limits.csv uses 50-digit Decimal arithmetic rounded to 12 places for display. Its three numerical columns approximate Z_n/2^n, P_n and E[z^N]. These are illustrations without certified rounding. The exact checks use integers and fractions and the strip formula of GST v3.45. They do not enumerate cell routes or independently establish that formula.

Build a copy of paper.tex twice in a separate directory using pdflatex -jobname=GST_v3.47_final_EN paper.tex. From the extracted directory compare the resulting BUILD.pdf with the distributed file using PyMuPDF 1.26.6.

    python3 code/pdf_check.py BUILD.pdf GST_v3.47_final_EN.pdf

results/pdf_check.json records hashes of text and RGB pages at 100 dpi. Renderer and font versions matter. results/tex_build.log is the log of the second pass for the original build. Library storage changed the binary encoding. The distributed PDF is the retrieved copy, verified against a separate build for text and RGB equality on every page.

PROOF_ja.md provides the Japanese proof. REVIEW.md lists the checks for this release. ZENODO.md holds deposit metadata.
