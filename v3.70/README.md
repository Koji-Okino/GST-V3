# Generative Structural Theory v3.70 — Even Split Degrees and a Lower Bound of Thirty for Five Binary Forms

Preprint · Koji Okino · SD Lab LLC · 17 December 2026  
DOI 10.5281/zenodo.25316015

Read GST_v3.70_EN.pdf or paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md lists deposit fields. REVIEW.md maps the claims to their checks. The results are necessary conditions. No arithmetic construction reaching the threshold is claimed.

## Reproduce

Linux or WSL with Python 3.10 or later. Install SymPy 1.14.0 for the symbolic tests. Run one process at a time. The scripts limit address space to 27,500,000,000 bytes or a lower existing limit.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log

The script checks the split multiplicities, polynomial identities, all 120 orders and all 32 parity assignments per order. It enumerates sorted positive singleton degrees for n divisible by three through 180 and checks the five seeds. Of 68,110 sorted profiles, 2,001 satisfy the pair bound and 160 also satisfy parity. For each of the 2,001 profiles the script compares diagonal parity with evenness of all five entries in all 120 label orders (240,120 checks, including repeated values). It checks feasibility separately at each of the 60 degrees. The real-zero argument and the proof for unbounded degrees are in the paper. No test constructs a polynomial family.

## PDF

Use pdfTeX 1.40.26 with embedded URW base fonts, the packages in paper.tex and PyMuPDF 1.26.6.

    name=GST_v3.70_EN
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
