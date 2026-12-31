# GST v3.46 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25194666

Extract into an empty directory on Linux or WSL. Use CPython 3.11+ with assertions enabled. The mathematical checks use the standard library and limit address space to 27,500,000,000 bytes or a lower existing limit.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

The normal check recreates and compares both CSV files in memory. Use --write only in a working copy to regenerate them. counts.csv gives exact values for sides 3 through 22. digits.csv gives digit counts and truncated base-ten logarithms. All side labels are a = n + 2. The script uses exact rational endpoints and assumes correctly rounded Decimal.ln and Decimal.exp. For a positive integer N with more than 320 bits it uses m = floor(N/2^k) with m of length 320 bits and brackets N between m*2^k and (m+1)*2^k. Printed decimal prefixes are truncated. The constant enclosure uses n = 100. The overlap check at 120 uses the same theorem. The 1,600 consistency tests reuse the enclosure at 100.

Build paper.tex twice with pdflatex -jobname=GST_v3.46_EN in a separate directory. Compare the result with the distributed copy using PyMuPDF 1.26.6 from the extracted directory.

    python3 code/pdf_check.py BUILD.pdf GST_v3.46_EN.pdf

results/pdf_check.json records text and 100 dpi RGB hashes. Renderer and font versions matter. The distributed copy is retrieved after storage and may differ in binary encoding from the build recorded in results/tex_build.log.

PROOF_ja.md gives the proof in Japanese. REVIEW.md lists reproduction checks. ZENODO.md contains the deposit metadata.
