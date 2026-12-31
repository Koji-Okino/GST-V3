# Generative Structural Theory v3.71

A Six-Variable Test for Completing Ten Sextics at Degree Thirty

Preprint · Koji Okino · SD Lab LLC · 17 December 2026  
DOI 10.5281/zenodo.25316032

GST_v3.71_EN.pdf and paper.tex give the argument. PROOF_ja.md is the Japanese proof. ZENODO.md contains the proposed deposit fields.

## Exact test

Use Linux or WSL with Python 3.10+ and SymPy 1.14.0. Run one process at a time. The scripts set an address-space ceiling of 27,500,000,000 bytes subject to lower existing limits. From the package root run

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log
    PYTHONPATH=code python3 -B -c 'from complete import E,x,complete; print(complete({e:(x+i)**6 for i,e in enumerate(E,1)}))'

The last example returns ('constants', None). To supply different input, use complete(data) with the ten keys (i,j), 1 <= i < j <= 5. Give exact rational polynomials b_ij(x,1) of degree six in a single chart. Choose a common rational point outside the zeros of the ten forms as infinity before calling the function. The output uses this chart. Homogenize a_i to degree two and f_i to degree thirty, even when the affine degrees drop. A degree drop in two recovered quadratics would give a common root at infinity and is rejected.

The return is a rejection stage and None, or 'completion' and (a,c,f) as dictionaries. Stage tests include symbolic identities, a negative sextic input, a synthetic modular example with a repeated factor, one quartet and three examples of separation. The synthetic example tests congruences only. Both full systems have rank six. To test the omitted rows separately, check.py takes residues modulo b_12 = x^6 before imposing the C_k conditions. For k = 3 the kernel consists of pairs (a,a) and has dimension three. Adding the k = 4,5 blocks preserves it. Doubling only c_24 breaks the congruence and raises the stacked rank from three to six. This control concerns the local blocks only. No valid degree-thirty example is known here, so the successful end-to-end branch remains untested. The proofs of necessity, sufficiency and descent are mathematical arguments.

## PDF

Use pdfTeX 1.40.26, embedded URW fonts, the packages in paper.tex and PyMuPDF 1.26.6. From the package root run

    mkdir rebuild
    cp paper.tex rebuild/
    (
      cd rebuild
      export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
      for pass in 1 2
      do
        pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.71_EN paper.tex
      done
    )
    python3 -B code/pdf_check.py GST_v3.71_EN.pdf rebuild/GST_v3.71_EN.pdf > pages.local

The two clean builds agreed byte for byte. The comparison in results/pdf_check.json uses the separately distributed PDF first and the typeset PDF second. The ZIP contains the exact distributed PDF. Its metadata may differ from the local build. The comparison checks text and RGB renderings at 100 dpi on all five pages.
