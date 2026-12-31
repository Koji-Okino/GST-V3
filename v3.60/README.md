# GST v3.60 — One or Three Exact Matches with Two Variable Weights

Koji Okino · SD Lab LLC · 17 December 2026 · Final preprint · DOI 10.5281/zenodo.25258689

Read `GST_v3.60_EN.pdf` for the English paper. The archive contains the source `paper.tex`, the Japanese proof `PROOF_ja.md`, the registration text `ZENODO.md`, a ten-item checklist in `REVIEW.md`, and the programs and results listed below.

## What the bounds mean

Theorems 1–3 and 5 are analytic. Theorem 4 combines the analytic estimates on page 5 with the interval calculations in `code/cusp.py`. For every row of `results/cusp.csv`, divide each integer endpoint by 10 raised to the power in the final column. All bounds are strict.

| Rows | Quantity |
| --- | --- |
| x, t, a, b | The cusp location q, maximum T and critical weights `a_*` and `b_*` |
| example_2, example_4, example_8, example_15 | K at tilt C/25 minus 53/25 at the four indicated arguments |
| x1, x2, x3 | The three simple matches at a = 24/25 and b = 53/25, in increasing order |

The code checks opposite signs of H″ before bisection and at the final endpoints. The radius used for each centered difference is 10⁴ times the square of the step. It covers the Taylor error. The additional radius 10⁻²³ covers transport across the bracket for q. The wide sign brackets for the three matches, together with the root bound, give existence and simplicity. The code then checks both endpoint signs of each narrower bracket directly. The 126 samples in `results/curve.dat` are for illustration only. The plot shows the part around the crossings.

## Reproduce the calculations

Run sequentially from the extraction directory on Linux or WSL with assertions enabled. Each Python program caps its address space at 27,500,000,000 bytes or the lower existing limit. The reference environment used Python 3.12.16, python-flint 0.9.0 with FLINT 3.6.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python3 -B code/cusp.py 192 > first.local
    python3 -B code/cusp.py 224 > second.local
    cmp first.local second.local
    cmp first.local results/cusp.csv
    python3 -B code/curve.py > curve.local
    cmp curve.local results/curve.dat

The two precision runs agreed byte for byte on all eleven rows. The manifest covers every file in this archive except itself.

## Rebuild the English paper

Use pdfTeX 1.40.26 and the packages in `paper.tex`. Repeat the following block for a second clean build.

    work=$(mktemp -d)
    cp paper.tex "$work/"
    mkdir "$work/results"
    cp results/curve.dat "$work/results/"
    name=GST_v3.60_EN
    (
        cd "$work"
        export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
        pdflatex -halt-on-error -jobname="$name" paper.tex
        pdflatex -halt-on-error -jobname="$name" paper.tex
    )
    python3 -B code/pdf_check.py "$name.pdf" "$work/$name.pdf"
    sha256sum "$work/$name.pdf"

Two clean builds agreed byte for byte. The distributed PDF carries additional C2PA metadata. The first hash in `results/pdf_check.json` identifies the distributed file and the second identifies the clean build. The script compares page text and RGB pixels at 100 dpi for all six pages. Rendering digests can vary with software versions. The log in `results/tex_build.log` abbreviates a local font map path as LOCAL_TEX.
