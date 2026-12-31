# GST v3.48 — Final preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25198475

Extract to an empty directory on Linux or WSL. Run from its root with CPython 3.11+ and assertions enabled. The program limits address space to 27,500,000,000 bytes or a lower existing limit.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log

The default run compares both CSVs in memory. Use --write on a working copy to regenerate them. exact.csv lists the shifted dimensions n and m, path count, minimizing trace count, maximum family size and constructed family size. All weight checks assume the counting formula in GST v3.45. The enumeration visits dimension paths, not individual cell routes. The additional mesh tests check connectors and piece counts, including m = 10^100 + n, without expanding long paths.

growth.csv uses binary floating point, natural logarithms and eight decimal places. The denominator of the fourth column is nm. The last column divides nm minus log M by m times the cube root of n. The results are illustrative and not interval bounds. Platform differences in the last digit can cause byte comparisons to fail.

Build paper.tex twice in a separate directory with pdflatex -jobname=GST_v3.48_final_EN paper.tex. Compare the rebuilt PDF with the distributed copy using PyMuPDF 1.26.6.

    python3 code/pdf_check.py BUILD.pdf GST_v3.48_final_EN.pdf

results/tex_build.log records the second pass of the original build. The stored PDF has a different binary encoding. This archive includes the retrieved copy. results/pdf_check.json compares its extracted text and RGB samples at 100 dpi with a separate build. Rendering depends on fonts and software versions.

PROOF_ja.md contains the Japanese proof. REVIEW.md lists review questions. ZENODO.md contains the deposit metadata.
