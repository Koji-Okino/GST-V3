# GST v3.65 — The Sharp Constant for Four Near-Zero Weights

Preprint · Koji Okino · SD Lab LLC · 17 December 2026 · DOI 10.5281/zenodo.25296058

Read GST_v3.65_EN.pdf. The source is paper.tex. See PROOF_ja.md for the Japanese proof, ZENODO.md for deposit metadata and REVIEW.md for the checklist.

The only prior results used directly are from GST v3.64 (DOI 10.5281/zenodo.25296020). The arithmetic checks concern integer offsets and rational enclosures. The passage to positive weights uses Lemma 4 of that paper. The range at and above 1/13 is open for equality.

## Reproduce the arithmetic

Use Python 3.10 or later on Linux or WSL with assertions enabled. Both scripts cap address space at 27,500,000,000 bytes or the lower existing limit. Run from the extracted root.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log

The polynomial identities after clearing denominators have degree at most 20 and are tested at 21 distinct integers. The bracket for the maximum uses positive factors on the final bisection interval. The arithmetic enumeration counts reflected sets separately. The family check covers 10,570 odd and 5,262 even denominators counted with their admissible numerators.
## Rebuild the English paper
For the page check install PyMuPDF 1.26.6. Reference build with pdfTeX 1.40.26, TeX Live 2025/dev (Debian), Pazo, Helvetica, Courier and the packages in the preamble.

    mkdir -p rebuild
    cp paper.tex rebuild/
    name=GST_v3.65_EN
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

The reference builds in two clean directories agreed byte for byte. Storage adds provenance information to the distributed PDF. The JSON gives the distributed and typeset hashes in that order, and per-page text and RGB hashes at 100 dpi. Rendering and hashes can vary with the installed software. The local font map path is abbreviated in results/tex_build.log.
