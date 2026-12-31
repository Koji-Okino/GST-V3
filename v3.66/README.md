# GST v3.66 — A Three-Sevenths Lower Bound for Five Near-Zero Weights

Preprint · Koji Okino · SD Lab LLC · 17 December 2026  
DOI 10.5281/zenodo.25296077

Read GST_v3.66_EN.pdf. The source is paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md contains the deposit fields. REVIEW.md lists the checks for review.

The exponent 3/7 is a lower bound. Attainment remains open. The elementary exponent argument uses the divisibility in Section 1 and compactness. The stated constant uses the exact maximum certificate. The rank calculation is separate. Only the transfer to the weights and the previously known bounds use GST v3.64.

## Reproduce

Linux or WSL, Python 3.10+, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6. Scripts cap address space at 27,500,000,000 bytes or a lower existing limit. Run one process at a time from the extracted directory.

    set -e
    sha256sum -c SHA256SUMS.txt
    OPENBLAS_NUM_THREADS=1 python3 -B code/check.py > check.local
    cmp check.local results/check.log

The driver checks symbolic identities and enumerates primitive sets through span 50, counting reflections separately. It then runs rank.py and maximum.py. The latter uses Python integers in object arrays. Its common scale is lcm(binomial(8,j)) cubed, multiplied by 2^24 per octree level. In the central box each axis contributes an additional factor 256^8 to the matrix coefficients. All signs are exact.

## English PDF

Use pdfTeX 1.40.26, TeX Live 2025/dev, with the fonts and packages in the preamble.

    name=GST_v3.66_EN
    mkdir rebuild
    cp paper.tex rebuild/
    (
      cd rebuild
      export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
      for pass in 1 2
      do
        pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname="$name" paper.tex
      done
    )
    python3 -B code/pdf_check.py "$name.pdf" "rebuild/$name.pdf" > pages.local

The two clean builds agreed byte for byte. The standalone copy may contain additional provenance metadata. The distributed and built hashes appear in that order in results/pdf_check.json, followed by text and 100 dpi RGB hashes. Versions of fonts and rendering software may affect local results.
