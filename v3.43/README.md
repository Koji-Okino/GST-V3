# GST v3.43 — Minimal Cost Traces on Every Rectangular Grid
Koji Okino · SD Lab LLC · 15 December 2026 · DOI 10.5281/zenodo.25193079

Extract in an empty directory on Linux or WSL. Use Python 3.11+ with assertions enabled. Only the standard library is required. The program caps its address space at 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py

The default run rebuilds all three tables in memory and compares their exact bytes. To regenerate in a working copy, append --write. Compare the console output with results/run.log.

- grids.csv gives every grid with 1 <= a <= b <= 10. The unrestricted computation forms unions and intersections of bit sets, groups identical lists and removes dominated lists in lexicographic order. It checks the entire map of minimal lists to full dimension-path counts against the strip construction.
- minima.csv gives each minimum as a space-separated sequence and counts full dimension paths yielding it. The final two steps are included for a >= 2. This is not a count of cell-level routes.
- counts.csv compares walk propagation, the finite binomial sum and inverse-series coefficients for m = 0 through 40 and d = 1 through 40. The short side is m+2. Square grids are treated separately in the first two tables.

Compile paper.tex twice with pdfLaTeX using -jobname=GST_v3.43_EN. The log in results records the second pass. pdf_check.json compares page text and 100 dpi RGB pixels between the second pass and the distributed PDF. Run python3 code/pdf_check.py BUILD.pdf GST_v3.43_EN.pdf with PyMuPDF installed to compare two builds on the same system. PROOF_ja.md contains the Japanese proof.
