# GST v3.45 — Counting All Cost Traces with the Fewest Grid Routes
Koji Okino · SD Lab LLC · 15 December 2026 · DOI 10.5281/zenodo.25193233

Extract into a fresh directory on Linux or WSL. Run with Python 3.11+ and assertions enabled. The numerical program uses the standard library with an address-space cap of 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py

Compare stdout to results/run.log. The normal run compares generated CSV bytes with the included files. Use --write only in a working copy to regenerate the tables.

- results/intervals.csv records each minimal list and its top, its number of minimizing traces (weight), the minimum route count L, the distinct strict tests for that list and the smallest route count among them.
- results/grids.csv summarizes the 21 grids. Empty traversal fields mean the traversal was omitted. Candidates count distinct immediate successors examined per grid, including ties. The traversal starts at all minimal lists and follows every successor with count L. Monotonicity ensures completeness.
- results/four_rows.csv gives the sum over row positions for b from 5 through 100 and the separate square case at 4.
- The numerical checks generate the Pareto front from all dimension paths, use integer propagation on pairs of cell masks, and compare against a strip recurrence for nonsquares. Counts for large intervals are derived combinatorially.
- PROOF_ja.md contains the Japanese proof. REVIEW.md lists proof and computation checks. ZENODO.md contains deposit metadata.

Build paper.tex twice with pdflatex -jobname=GST_v3.45_final_EN in a separate directory. Use PyMuPDF 1.26.6 and run the following from the extracted directory, substituting the rebuilt PDF path.

    python3 code/pdf_check.py BUILD.pdf GST_v3.45_final_EN.pdf

The JSON records text and RGB digests at 100 dpi. Font and renderer versions can affect the comparison. The distributed PDF is the copy retrieved after storage. Its binary encoding and size differ from the compiler output. The final build log is in results/tex_build.log.
