# Generative Structural Theory v3.0

**Predicting Global States from Local Observations in a Rewiring Graph**

Koji Okino, SD Lab LLC · 11 December 2026 · Research draft 03 (radius clarification)

This package supports review of a mathematical model. DOI: 10.5281/zenodo.25053174, supplied by the author. No external files are required to check the numerical results.

This is an editorial revision of research draft 02. Lemma 2 now explicitly measures the residual radius from the centre, in both the English paper and the Japanese proof. The theorem statements, formulae, numerical programs, stored results and figure coordinates are unchanged. See RELEASE_NOTES.md for the exact change scope and pending review work. The research-draft status is retained.

## Reading guide

- The English paper and its sources are GST_v3.0_research_draft_03_EN.pdf, paper.tex and curves.tex. PROOF_ja.md contains the Japanese argument.
- The observer sees rooted, induced, unlabelled balls at a given hub. The predicted states are full unrooted graphs up to isomorphism at a common update. The reference trace is the entire sequence of views of a one-packet input. The counting formula is specific to this trace and the promised family.
- The computation splits into the full-state predictor, the compatibility test for a local trace, and the count of distinct future states after timing data merge. An observation with 187 compatible states has no built-in probability measure.
- CHECKS.txt gives the check scope, provenance, draft corrections and open questions for review. SOURCES.csv identifies preliminary materials and is not needed at runtime. ZENODO.md is a proposed description for later editorial review.

## Reproduction

Use a normal Python 3.10 or later interpreter with assertions enabled. The tests use NumPy. See CHECKS.txt for tested versions. From the extracted directory run

    python -B forecast.py
    python -B forecast.py 120 20 30 55 56 75 98
    python -B check.py
    python -B seeds.py

The first three numerical parameters are N, k and h. The rest are absolute target updates t at least h. For the graph radius use d = k + 11. The script prints the spectrum at h and one count for each requested time. For large N, call count directly to avoid printing the spectrum. The program checks a stored result by default. The optional flag --create writes a new results.json only if no such file exists.

To predict from a graph using only the Python standard library, use the following in the extracted directory.

    from graphs import make, decode
    from forecast import start, remaining, jump
    a = start(120, (1,2), (44,))
    g = make(jump(a,30))[0]
    now = decode(g)
    assert remaining(now) == 24
    future_graph = make(jump(now,10**12+1))[0]

Input graphs are lists of adjacency sets with consecutive integer vertex identifiers and no semantic labels. The output can use a different numbering. The model is a promise problem. These functions are not validators of arbitrary graphs or initial arrays.

The optional commands below recreate the step curves and typeset the English source in a separate working copy. They require Python and a TeX distribution with the packages listed at the top of paper.tex. PDF metadata and binary encoding vary with the build environment.

    python -B plot.py
    pdflatex paper.tex
    pdflatex paper.tex

The manifest lists all other members. In an environment providing sha256sum use

    sha256sum -c SHA256SUMS.txt
