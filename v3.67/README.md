# GST v3.67 — Thirteen Necessary Splits for Five Near-Zero Weights

Preprint · Koji Okino · SD Lab LLC · 17 December 2026  
DOI 10.5281/zenodo.25315958

Read GST_v3.67_EN.pdf or paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md lists deposit fields. The results are necessary conditions. No arithmetic construction reaching the threshold is claimed.

## Reproduce

Linux or WSL with Python 3.10 or later. The integer tests use the standard library. Run one process at a time. The scripts limit address space to 27,500,000,000 bytes or a lower existing limit.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log

The script constructs the incidence rows from the partitions, verifies the two products for every distinguished pair, checks the rational witnesses after clearing denominators and enumerates primitive sets through span 50 with a checkpoint at 40. For every equal sum it checks G | 2txy and the valuation bound at all primes dividing t. It also counts the integral degree profiles allowed by Theorem 2 for degrees 1 through 9. Reflections count separately. The finite sample does not test asymptotic existence.

## PDF

Use pdfTeX 1.40.26 with embedded URW base fonts, the packages in paper.tex and PyMuPDF 1.26.6.

    name=GST_v3.67_EN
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

Two clean builds matched byte for byte. A separately downloaded PDF may carry additional provenance metadata. The comparison log lists the distributed and rebuilt hashes followed by text and 100 dpi RGB hashes. Font or engine changes can affect local results.
