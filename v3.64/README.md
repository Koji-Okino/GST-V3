# GST v3.64 — The Two-Fifths Law for Four Near-Zero Weights

Final version · Koji Okino · SD Lab LLC · 17 December 2026 · DOI 10.5281/zenodo.25296020

Read GST_v3.64_EN.pdf. The source is paper.tex. See PROOF_ja.md for the Japanese proof, REVIEW.md for the review checklist and ZENODO.md for deposit metadata.

The analytic inputs are Lemmas 2 and 4 of GST v3.63, DOI 10.5281/zenodo.25295997. The computations test the arithmetic of offsets. They do not sample the actual weights or demonstrate convergence numerically. The sharp four-point constant, the largest valid exponent range for the construction and the existence of exact zeros remain open.

## Reproduce the arithmetic

Run from the extracted root on Linux or WSL with Python 3.10 or later and assertions enabled. The scripts cap address space at 27,500,000,000 bytes or the smaller existing limit. No third-party packages are needed for arithmetic.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/identities.py > identities.local
    cmp identities.local results/identities.log
    python3 -B code/check.py > check.local
    cmp check.local results/check.log

The interpolation check uses degree at most 12 because each minor is a product of three polynomials of degree at most four, and K has degree ten. The exhaustive check keeps both orientations. Each tuple lists x, y, h, G and the four reduced minors in deletion order. The finite maximum is over asymmetric primitive sets of span at most 200 only.

## Rebuild the English paper
For the page check install PyMuPDF 1.26.6. Reference build with pdfTeX 1.40.26, TeX Live 2025/dev (Debian), Pazo, Helvetica, Courier and the packages in the preamble.

    mkdir -p rebuild
    cp paper.tex rebuild/
    name=GST_v3.64_EN
    (
      cd rebuild
      export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
      for pass in 1 2
      do
        pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname="$name" paper.tex
      done
    )
    python3 -B code/pdf_check.py "$name.pdf" "rebuild/$name.pdf" > pages.local
    cmp pages.local results/pdf_check.json

The reference builds in two clean directories agreed byte for byte. Storage adds provenance information to the distributed PDF. The JSON gives the distributed and typeset hashes in that order, and per-page text and RGB hashes at 100 dpi. Rendering and hashes can vary with the installed software. The local font path is abbreviated in results/tex_build.log.
