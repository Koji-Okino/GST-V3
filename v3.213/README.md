# Generative Structural Theory v3.213 — Top Weights and Equal-Mass Intersections at Mixed Gaps

Final distribution · Preprint · 2 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25860683  
Series repository https://github.com/Koji-Okino/GST-V3

## Changes from the first draft

All six theorems, 57 numbered equations, the five rows of (57), the
polynomial relation, and the registration text are unchanged. The last
example after (57) now shows the three individual extractions in (52).
Their signed sums for u = 5,6,7,8 are -57,-39,-30,3. The first positive
term is still 3x^(4p+11). The correction affects three negative entries
in the prose of the first draft.

Section 2 connects the subscript of the earlier cutoff to (5). Sections
3 and 4 specify which notation is local and the nondecreasing order of
each list of excesses. Section 6 identifies the exchanged columns by
their parts as well as their indices. The new ninth check, cross213.py,
recomputes finite evaluations from (27). It shares the mathematical
assumptions of the proof.

## Reproduction

Use a clean extraction and Python 3.12 with assertions enabled. Start in the directory containing SHA256SUMS.txt. The saved verification workflow uses Ubuntu 24.04 and Python 3.12. Local runs use Debian 13 and Python 3.12.16.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

To check all 28 members against the original ZIP as well, keep the ZIP outside this directory and use

    python -B code/replay.py --full --archive ../GST_v3.213_distribution.zip

The manifest covers 27 files. The runner compares nine transcripts and checks the inventory before and after execution. It uses four worker streams by default. Set GST_STREAMS=1 for serial execution. On platforms with RLIMIT_AS each Python process is capped at 1650000000 bytes. The offline tests need no TeX installation. Keep text files in UTF-8 with LF endings. Do not add caches or build products inside the extracted tree. The total computation budget is 27,500,000,000 bytes.

## Proof and code map

- Section 2. cluster213.py computes three integer ranks with and without the total-mass derivative. The general lower bound is proved in the text.
- Sections 3 and 4. top213.py verifies a relation on every column and certifies the complementary rank. code/relation213.json contains 102 arrays of triples [i,j,a] representing a*N^i*c^j. Row order is specified on page 16. Represent each multiset as a nondecreasing tuple before sorting the rows. Empty lists represent zero. In the logs y denotes c.
- Section 5. strict213.py proves two additional bands and checks signed sums separately using the same test lists.
- Section 6. sign213.py includes the two-minor resultant and full coefficient comparisons. It uses formal representatives for the counting identities.
- Section 7. stable213.py expands the rational bound, verifies five families, and compares 180 formal coefficients plus all 94 values in the five family vectors to the full product. Its log lists all three extractions for the example after (57).
- audit213.py enumerates partitions directly and uses balanced splits in the finite rank comparisons. It also checks clipped coefficient identities. A supplement in the same program computes ten original coefficient grids directly at the top and the preceding row weight, including height four. Each coefficient is checked using a recurrence before clearing denominators.
- bands212.py contains shared matrix routines extracted from v3.212. Fixed numerical lower bounds use modulus 10009. The symbolic determinants are computed in characteristic zero. Selected rows and columns are zero-based. The log for top213.py uses global indices. Other minors use indices in their local lists.
- cross213.py computes the 55 fixed ranks over the rationals from direct signed sums. It evaluates each of the 63 symbolic minors once and compares it to the logged product, including multiplicities and scales. Some evaluation points are formal. The two order-102 minors are also checked at (N,M,H) = (8,13,17), (9,14,19), (10,17,23). The program recomputes the resultant degree and its integer roots using SymPy. At (9,16,19), (10,18,23), (11,20,29) it checks the relation on all 170 columns and computes rank 101. These are finite cross-checks, separate from the symbolic proofs.
- documents.py compares the two unnumbered worked examples to the numerical transcripts and checks the English source, the Japanese proof, registration data, research logs and PDF. tamper213.py tests modified copies in memory.

## Reading the evidence

The paper distinguishes computed proofs from sample checks. The matching of the predicted boundary series through weight 4p+11 and the eventual lower bound do not settle the full series. No independent review or hosted workflow result is claimed.

## Publication and license

The DOI is the identifier assigned for this preprint. Publication on
Zenodo and a hosted GitHub Actions run are separate steps. The paper
and verification materials follow the series license, CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

## Rebuilding the PDF

Copy paper.tex to an empty directory and run pdfLaTeX three times with TeX Live, mathpazo and the packages in the preamble. The reference build used pdfTeX 1.40.26 on Debian 13 with the URW base fonts. Run the following export before the three passes.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.213_EN paper.tex

The standalone file GST_v3.213_EN.pdf was read back after storage and included unchanged in this ZIP. Its bytes changed during storage. Compare text, bookmarks, links and page rasters at 100 and 200 dpi with the reference build by running the following from the extracted directory. Add --strict before the path to require identical original build bytes too.

    python -B code/documents.py ../build/GST_v3.213_EN.pdf

Original typeset PDF SHA-256  
e3399415efdba3a331fa8bbeb0a3c630bfa4cf2a09d449d21954577e9225a6b2

Distributed PDF SHA-256  
076e5a0c808a2f6dac9374b4171a446e925502d59b2f9773941b6315d889294b
