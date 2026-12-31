# Generative Structural Theory v3.72

Recovering Two Quadratics from One Sextic Congruence

Koji Okino · SD Lab LLC · Preprint · 18 December 2026  
DOI 10.5281/zenodo.25316040

The English paper is supplied as PDF and paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md gives the deposit fields. REVIEW.md lists review questions.

## Reproduce the calculations

Use Linux or WSL, Python 3.10+ and SymPy 1.14.0. Run commands sequentially from the package root. The code imports the address-space limit from base71.py (27,500,000,000 bytes or a lower existing limit).

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log
    PYTHONPATH=code python3 -B -c 'from local72 import E,x,complete; print(complete({e:(x+i)**6 for i,e in enumerate(E,1)}))'

The last command returns ('constants', None). The module base71.py is complete.py from v3.71. The new entry point is local72.complete(data,choice=0). Use keys (i,j) for all ten edges i < j and exact rational polynomials in x. Choose a chart preserving all ten degrees six. Choices 0 through 3 select edges 12, 34, 35, 45 respectively. Each successful return contains ('completion',(a,c,f)). Homogenize a to degree two and f to degree thirty in the same chart. Other returns name a rejection stage with None. Invalid inputs raise an exception.

The helper residues assumes normalized consistent constants. For valid inputs pass list(residues(b,c)) to combine and its two outputs to least_degree. Use Poly values over QQ for these helpers. The least degree pertains to the four congruences. The 3 by 3 rank in the local test and the 42 by 6 rank in the global test are different quantities.

## Scope of verification

For equation (3), the first test expands the products in U and V. The second identifies the difference between the middle and right expressions as b_1m b_2m times the left side of (1) for 1, 2, k, l. It also substitutes generic two-by-four minors and checks that reversing the final sign breaks the identity. These symbolic tests require no completion.

The examples with individual moduli and with abstract CRT data test interpolation. The synthetic ten sextics test shared congruences only. Their cross products vanish modulo the shared factors, which is sufficient for comparing duplicate rows. They need not satisfy the full identities (1). Tests with all thirteen indices use D = x^24 and R = 1 + x^m. The last block comparisons use abstract residues with four distinct moduli. No degree-thirty completion is known here. The positive end-to-end path remains untested.

## PDF comparison

Use pdfTeX 1.40.26 with embedded URW fonts, the packages in paper.tex and PyMuPDF 1.26.6.

    mkdir rebuild
    cp paper.tex rebuild/
    (
      cd rebuild
      export SOURCE_DATE_EPOCH=1797552000 FORCE_SOURCE_DATE=1 TZ=UTC
      for pass in 1 2
      do
        pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.72_EN paper.tex
      done
    )
    python3 -B code/pdf_check.py GST_v3.72_EN.pdf rebuild/GST_v3.72_EN.pdf > pages.local

Two clean builds agreed byte for byte. The package contains the distributed PDF. File hashes may change during distribution. The comparison in results/pdf_check.json checks text and RGB renderings at 100 dpi on each page. Font versions can affect reproduction. The build log records the disabled shell escape warning. No external figure conversion is needed.
