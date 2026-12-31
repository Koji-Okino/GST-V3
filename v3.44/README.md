# GST v3.44 — Which Cost Traces Have the Fewest Grid Routes?
Koji Okino · SD Lab LLC · 15 December 2026 · DOI 10.5281/zenodo.25193105

Extract in an empty directory on Linux or WSL. Use Python 3.11+ with assertions enabled. The numerical checks use the standard library and cap the address space at 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py

Compare with results/run.log. The default run regenerates both CSV tables in memory and checks their bytes. Use --write only in a working copy to rewrite them.

The program forms the Pareto front from unrestricted dimension paths. For each word it propagates integer counts on pairs of cell masks, grouping moves according to whether the other side already contains the cell. The unrestricted word search branches on both labels whenever possible. It checks every cover in this smaller sample and tests the two-row endpoint characterization.

- results/grids.csv lists grids with 1 <= a <= b <= 8. The last two fields are blank outside the full word search (ab <= 16).
- results/covers.csv has one row per minimal list and eligible closure index k. The coordinates are from one representative path. Square representatives can exchange r and c without changing the test. A tie has value 1. Different covers are counted as tests, without deduplicating upper endpoints.
- PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit metadata.

Compile paper.tex twice with pdfLaTeX using -jobname=GST_v3.44_EN. The final pass log is in results/tex_build.log. To compare a build with the distributed PDF, install PyMuPDF 1.26.6 and run python3 code/pdf_check.py BUILD.pdf GST_v3.44_EN.pdf. The included JSON records text and 100 dpi RGB checks on the build system. Font and renderer versions can affect these results.

The program checks the rise plus block length on every distinct dimension-path list in the sample, excluding the first block and the final block of n values. For all 322 tying covers with at least three rows it also checks that the upper trace is absent from the path lists and dominates a unique minimal trace.
