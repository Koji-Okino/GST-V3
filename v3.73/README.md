# Generative Structural Theory v3.73

Ten Hankel Ranks Detect Common Factors in Degree-Thirty Completion

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25325974

The paper is supplied in English as PDF and paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit fields. REVIEW.md lists points for review.

## Reproduction

Use Linux or WSL with Python 3.10+, SymPy 1.14.0 and PyMuPDF 1.26.6 for the optional PDF comparison. Run sequentially from the extracted root. The Python programs cap the address space at 27,500,000,000 bytes or a lower existing limit.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log
    PYTHONPATH=code python3 -B -c 'from rank73 import E,x,decide; print(decide({e:(x+i)**6 for i,e in enumerate(E,1)}))'

The last command returns ('constants', None). The function rank73.decide expects the ten keys (i,j) with 1 <= i < j <= 5 and rational polynomials in x, in a chart preserving degree six. Invalid inputs raise an exception. Rejection stages are constants, global and local. The latter returns the ten ranks along with the stage. The completion stage returns the ranks on acceptance. For actual reconstruction use local72.complete on the original data. The modules base71.py and local72.py are unchanged from v3.72.

## Verification scope

The symbolic tests verify (2), the common multiplier of the three Pluecker terms, (3) for generic minors, and factor incidence for (4). Abstract CRT tests use four repeated sextics (x-i)^6 for i from 0 through 3. For each least degree mu up to two and each distribution of total h at most mu, the primitive pair is (1,1+x^(mu-h)). At a modulus with assigned degree n, adding (x-i)^(6-n) to the ratio forces exactly n powers in the multiplier. The code checks that the global rank equals 3 + mu and compares direct systems, least degrees and local ranks. The decision routine tests all ten ranks whenever the global kernel is nonzero, including cases where the optional early rejection in Section 4 applies.

Backtracking enumerates all permutations with disjoint images. Each of the twenty coefficients in (7) is counted separately. The negative control selects one pivot as its own modulus and misses the corresponding two-label contribution. Synthetic sextics with unit constants test only modular arithmetic and agreement with the v3.72 pivot. The example sent to decide fails the constant test. No full positive example or end-to-end test beyond that stage is supplied. The formal rank distributions need not arise from sextics satisfying (1).

## Rebuild the paper

Use pdfTeX 1.40.26 with the packages in paper.tex and embedded URW fonts.

    mkdir rebuild
    cp paper.tex rebuild/
    (
      cd rebuild
      export SOURCE_DATE_EPOCH=1797552000 FORCE_SOURCE_DATE=1 TZ=UTC
      for pass in 1 2
      do
        pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.73_EN paper.tex
      done
    )
    python3 -B code/pdf_check.py GST_v3.73_EN.pdf rebuild/GST_v3.73_EN.pdf

Two clean builds agreed byte for byte. The distributed PDF can differ in file hash. The comparison checks extracted text and RGB renderings at 100 dpi on each page. Font versions may affect reproduction. The shell escape warning requires no external figure conversion.
