# GST v3.59 — Sharp Root Counts for Weighted Truncations of the Square-Root Transition

Koji Okino · SD Lab LLC · 17 December 2026 · Final preprint · DOI 10.5281/zenodo.25258665

Read `GST_v3.59_EN.pdf` for the English paper and `PROOF_ja.md` for the Japanese proof. The archive also contains the source `paper.tex`, a review checklist in `REVIEW.md` and the registration text in `ZENODO.md`.

Theorem 1 classifies the counts attainable as weights vary within each fixed pattern of comparisons with one. The all-zero vector is excluded. All counts in Theorem 1 include multiplicity. The last paragraph of Section 4 deals with distinct roots. In Section 5 use the exact weights in (5). Rounding the first weight to one changes the problem.

## Scope of the checks

The general results are proved analytically using the cited inputs, including the previously certified finite-order bounds for the exact matches in [3]. The new programs supply reproducible numerical illustrations and finite checks. The count of five in Section 5 follows already from (5), (6) and the global upper bound.

Run sequentially on Linux or WSL with Python assertions enabled. Each program caps its address space at 27,500,000,000 bytes or any lower existing limit. The reference environment used Python 3.12.16, python-flint 0.9.0 with FLINT 3.6.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. The rational and pattern checks need only the standard library.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python3 -B code/rational.py > rational.local
    cmp results/rational.log rational.local
    python3 -B code/patterns.py > patterns.local
    cmp results/patterns.csv patterns.local
    python3 -B code/example.py > example.local
    cmp results/example.csv example.local
    python3 -B code/example.py 224 > example224.local
    cmp results/example.csv example224.local

A successful comparison is silent. The manifest covers every distributed file except itself.

## What each program checks

1. `rational.py` uses exact fractions for the weight bounds, the two ordinary-scale signs and the four pairs of distant signs. It verifies the last bound of (6) at the upper endpoint. For the limiting peak set q = u²/2 and expand exp(q) − u² Σ q^k/(k! (2k+1)). At the two rational endpoints in the script, q < 1. The terms from index 32 onward in each positive series have sum at most (q^32/32!)/(1−q/33). Opposite signs and the uniqueness in Theorem 5 bracket the constant.
2. `patterns.py` runs over all 9,840 words of length 1 to 8 on the alphabet −, 0, +. The positive_counts column totals the allowed positive counts over the patterns of that length, including the count 1 when the variation is zero. The combined total is 19,684. For each different nonempty set of selected exponents it tests every ordered composition of the number of selected exponents, placing the nodes at successive positive integers. The 4,916 systems are solved by exact elimination. The last monomial has coefficient one after normalization. The script checks alternating signs and every prescribed derivative, including nonvanishing at the first unrestricted order. Arbitrary nodes and lengths are treated in the proof.
3. `example.py` encloses coefficients from the moment formula in [3, Section 6] and computes the four weights from (5). Each row of `results/example.csv` gives strict lower and upper endpoints. The weight intervals have width 10^−38. The match intervals have width 10^−13. Row x,0 is the ordinary match. Rows x,1 through x,4 use the index j of Section 5 in decreasing order of x. The code checks the signs again at the printed rational endpoints. For x,0 it evaluates the real integral in [3, (6)] with Arb ball integration and passes the analytic flag to the inner square root and logarithms. For the distant matches it uses the signed deficits directly and bounds the omitted tail by 7·13!/x^13. The default 192-bit output agrees byte for byte with the 224-bit output.
4. `pdf_check.py` compares text and 100 dpi RGB pixels on all eight pages. Use the same rendering library for both PDFs. Different versions can yield different digests.

## Rebuild the English paper

The reference build used pdfTeX 1.40.26 with the fonts and packages listed in the source. Use a fresh directory.

    build_dir=$(mktemp -d)
    cp paper.tex "$build_dir/"
    (
        cd "$build_dir"
        export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
        pdflatex -halt-on-error -jobname=GST_v3.59_EN paper.tex
        pdflatex -halt-on-error -jobname=GST_v3.59_EN paper.tex
    )
    python3 -B code/pdf_check.py GST_v3.59_EN.pdf "$build_dir/GST_v3.59_EN.pdf"

The two clean reference builds agree byte for byte. The distributed PDF includes additional C2PA metadata. The first SHA-256 in `results/pdf_check.json` belongs to the distributed PDF and the second to the clean build. The file `results/tex_build.log` replaces the local font map directory with LOCAL_TEX. Exact bytes can depend on TeX and font versions.
