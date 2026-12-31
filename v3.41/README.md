# GST v3.41 — Cost traces of 84-move geodesics
Koji Okino · SD Lab LLC · 15 December 2026 · DOI 10.5281/zenodo.25193000

Extract to an empty directory. Use Linux or WSL with Python 3.11+ and assertions enabled. Both programs use only the standard library and limit address space to 27,500,000,000 bytes.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/traces.py
    python3 -B code/words.py

The first program uses recursive grid subsets, checks all comparable-cell bounds for the two grids and tests the two-row counts up to b=10. In a separate working copy, --write regenerates grid_*.csv, traces.csv and weights.csv. The second uses a forward recurrence on binary words, checks every trace and weight, reads the witness directly from paper.tex and checks its legality and all close bounds. Both assume the decomposition in GST v3.40. The first program compares with results/v340_area.csv, copied from results/area.csv in GST_v3.40.zip (SHA-256 acf789e4a7e05c5e0cc2a0e3a46287c4f77d3c2e2fab985b2fa5d64094f2d8df).

## Tables

- grid_*.csv records each reversal trace and its route count. D decreases cost by one and U increases it by one.
- traces.csv has one row per full trace. Start at 22 and add the 84 increments to get all 85 costs. First identifies the first record reversed. Divide weight by 376220815692293924352 for a probability. Multiply weight by the two activation counts of v3.40 for the endpoint-specific geodesic count. The total includes both endpoints.
- weights.csv gives the number of traces of each weight. Use exact integers. Spreadsheet imports may round these values.
- run.log records both checks. The finite tests complement the general proofs in paper.tex and PROOF_ja.md.

## PDF

Run pdfLaTeX twice on paper.tex with -jobname=GST_v3.41_EN (TeX Live with mathpazo, courier, helvet, microtype and TikZ). The build log describes the raw PDF. The distributed PDF may include additional provenance metadata. results/pdf_check.json records both hashes and the common page text and RGB pixel hashes at 100 dpi in PyMuPDF. Build metadata can vary.
