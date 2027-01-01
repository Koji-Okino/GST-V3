# GST v3.2 research draft 01
Recovering Local Observation Histories from a Global Snapshot  
Koji Okino · SD Lab LLC · 11 December 2026  
DOI 10.5281/zenodo.25053272

## What the table means

At each known update, a column corresponds to one whole graph up to isomorphism. Its nonzero rows are the local observation histories compatible with that snapshot. Each cell counts isomorphism classes of initial graphs. The prior family matches a single arrival through update 30. The ring size and the absolute update are supplied to the decoder.

## Contents

- GST_v3.2_research_draft_01_EN.pdf, paper.tex and PROOF_ja.md contain the English paper, its source and Japanese proofs.
- inverse.py computes the weighted column from a promised cyclic array. v30_model.py implements the inherited snapshot reconstruction. The inverse uses the standard library only.
- check.py recomputes the finite checks. v30_graphs.py and observe.py supply the graph construction, whole-graph decoder and local-window canonicalization from the previous package.
- timeline_120.csv gives counts for every update from 30 through 106. Its history count uses observations from zero through the current update. Its occupied-pair count and weights are the same for infinite labels by Theorem 1.
- incidence_120_t98.csv contains the 47-by-8 matrix, including zero cells. Row labels encode the first gap and equality of the first two lanes. The row 'one' denotes one arrival. Column labels are complete ordered lane words modulo common permutation.
- results.json gives test populations, the late weight histogram and column totals. CHECKS.txt specifies coverage and limitations.
- incidence_figure.tex and matrix_figure.py supply the figure data and its generator. SOURCES.csv gives previous-release provenance. ZENODO.md contains registration text. RELEASE_NOTES.md specifies the review handoff. SHA256SUMS.txt hashes all other members.

## Run

Use Python 3.10 or later. Install NumPy for the checks. Run from this directory with assertions enabled.

    python -B inverse.py --time 98
    python -B check.py

For your own model snapshot, pass the cyclic array as one string with --snapshot and supply its absolute update with --time. The input must belong to the stated family at that update. The default example has word (1,2,4), gaps (44,32) and 120 columns. At update 98 its output lists seven first gaps (44 to 56) with weights (7,6,5,4,3,2,1).

The check compares all three stored outputs byte for byte. To reproduce Figure 1 from the matrix run python -B matrix_figure.py, then compile paper.tex twice with pdfLaTeX. Different PDF serializers can give different file hashes. The standalone release PDF and the PDF inside the ZIP have identical saved bytes.
