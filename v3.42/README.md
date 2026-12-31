# GST v3.42 — Preprint
Koji Okino · SD Lab LLC · 15 December 2026 · DOI 10.5281/zenodo.25193041

Extract in an empty directory. Run on Linux or WSL with Python 3.11+ and assertions enabled. Both entry points use only the standard library and cap address space at 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/rect.py
    python3 -B code/words.py

rect.py enumerates dimension paths and compares the minimal lists to the switch formula for b=4 through 20. For seven grids it checks the union of upper sets and the linear decision test against exact route counts from grid.py. The first five columns of each numeric log row are a, b, number of minimal lists, candidates, realizable words. The last column counts exclusions. In a working copy, append --write to the rect.py command to regenerate results/candidates.csv.

words.py uses a separate binary representation adapted from v3.41. In each word the position of the i-th A minus its rank counts preceding Bs. The absolute difference between the two counts counts disagreements involving that A. The sum therefore measures the reversal cost. A swap changes one pair. The two sides move in opposite directions. The auxiliary total uses 6,006 single-side paths. Equality of the two complete dictionaries does not depend on this auxiliary check. The program also enumerates all nonempty cell subsets for the bounds and runs the list recurrence.

Each row of candidates.csv describes one 30-letter word above the separate bounds on the 3 by 5 grid. Columns d3 and d4 record preceding opens. Class t2 or t3 means only that generator is dominated, both means both, and excluded means neither. The routes column counts labeled addition sequences. There is no double counting in the both class.

The English paper and Japanese proof are accompanied by a reproduction log and a review checklist. Compile paper.tex twice with pdfLaTeX using -jobname=GST_v3.42_EN. The TeX log describes the compiled PDF. pdf_check.json compares the compiled and distributed files by page text and RGB pixels at 100 dpi. Provenance metadata can change file hashes.
