# GST v3.63 — How Close Can Three Near-Zero Weights Be?

Final preprint · Koji Okino · SD Lab LLC · 17 December 2026 · DOI 10.5281/zenodo.25295997

Read GST_v3.63_final_EN.pdf. Source in paper.tex, Japanese proof in PROOF_ja.md, deposit text in ZENODO.md and review checklist in REVIEW.md. The sole direct mathematical dependency is GST v3.62, DOI 10.5281/zenodo.25295966.

## Scope

The asymptotic theorems concern normalized critical weights. The finite block study uses every gap from 10000 to 100000 inclusive. It makes no comparison with gaps outside this range. The existence of an exact zero, the optimal exponent range and the sharpness of the four-point bound remain open.

## Reproduce the finite study

Run from the extracted root on Linux or WSL with assertions enabled. The computation programs cap address space at 27,500,000,000 bytes or the smaller existing limit. Reference environment Python 3.12.16, python-flint 0.9.0, PyMuPDF 1.26.6, g++ on x86-64. Run sequentially.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python3 -B code/verify.py 192 > run192.csv
    python3 -B code/verify.py 256 > run256.csv
    cmp run192.csv run256.csv
    cmp run192.csv results/enclosures.csv
    python3 -B code/blocks.py > blocks.local
    cmp blocks.local results/blocks.log

The headerless witnesses.csv holds d, proposed J_d, and two integer point codes for orders J_d−1 and J_d. Preserve all digits. The checker validates both orders using GST v3.62 Section 6. Its output enclosures.csv has a header and strict lower and upper endpoints in units of 1e−7. The block scan uses integer comparisons. These computations share the branch approximation, analytic inequalities and arithmetic library with GST v3.62.

Optional candidate regeneration uses extended long double. Two refinements of the earlier point move it close to V = U from the side V < U. Point codes can depend on the platform. Only the interval tests establish validity.

    g++ -std=c++17 -O2 -Wall -Wextra code/propose.cpp -o propose.local
    ./propose.local > proposals.local
    cmp proposals.local results/witnesses.csv

## Rebuild the English paper

Reference build with pdfTeX 1.40.26, TeX Live 2025/dev (Debian), Pazo, Helvetica, Courier and the packages in the preamble.

    mkdir -p rebuild
    cp paper.tex rebuild/
    name=GST_v3.63_final_EN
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
