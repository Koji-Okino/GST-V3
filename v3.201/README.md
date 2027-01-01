# Generative Structural Theory v3.201 — Simultaneous Polynomial Powers and Differentiation at Pure Semigroup Gaps

Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25816223  
Series repository https://github.com/Koji-Okino/GST-V3

CC BY 4.0 · https://creativecommons.org/licenses/by/4.0/

## Reproduce the results

Use a clean extraction, Python 3.12 with assertions enabled and these two pinned dependencies.

    python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python -B code/replay.py --full

The eleven checks run in two streams by default. Set GST_STREAMS=1 to run serially.
Optional comparison against a ZIP outside the extraction

    python -B code/replay.py --full --archive ../GST_v3.201_distribution.zip

The 32 SHA-256 digests cover every file except SHA256SUMS.txt itself.
The runner expects exactly 33 files, no unlisted files and LF line endings.
Use a separate directory for scratch output, TeX products and logs.
It compares each regenerated stdout with results/<script>.log after
normalizing CRLF on stdout. The manifest checks integrity against a
trusted original. It is not a digital signature. With RLIMIT_AS a
1,650,000,000-byte address space ceiling applies per Python process.
The runner uses no network access and requires no C++ compilation.

## Contents and scope

The manuscript is paper.tex. The standalone English PDF is also in
this folder. PROOF_ja.md contains the Japanese proof with matching
equations. ZENODO.md contains the registration text. This preprint has
not undergone external peer review. The central
result treats coprime pure gaps. In particular the mixed case of
the twelfth coefficient remains open.

## Guide to the proofs

* The corollary on page 10 identifies the irreducible components and
  normalization of U(n,M), and proves reducedness and the Cohen-Macaulay
  property. The example shows what can fail under specialization.
* Page 18 derives (46) and (47) using Theorem 1. The proofs clarify
  the zero quotient in the root construction, the triangular elimination,
  the scope of the cubic comparison and the orthogonal complement in (56).
* Pages 26 and 27 describe the restriction and derivative calculations.
* Page 3 cites Theorem 1 and Proposition 1 of [2] for the two cases.
  Page 16 explains the change of Gaussian base in (44). The comparison
  uses Proposition 2.15 on page 15 of [3], arXiv version 3.

## Verification map

The proofs are in the manuscript. Finite computations check the following
ranges. Each program is directly runnable with python -B code/NAME.py.

* universal201 verifies Proposition 1 by uncentered integer matrices
  from both monic remainders. M=1..8, n=1..5, b=0, auxiliary degree k
  from zero through weight w=0..16. The 6,120 rows of dimensions are
  hashed in loop order with the exact serialization shown in the code.
* restrict201 expands the restrictions (10) into polynomial rings for
  M=1..6, n=1..4, 0<=k<=w<=10. It computes the ranks of the images
  over the rationals using integer matrices. The 69 profiles across
  24 pairs give 1,584 bidegrees. The common digest with universal201
  compares the full ordered dimension lists on this range.
* simultaneous201 computes both tails by homogeneous reduction over
  the rationals. CASES gives all 20 input triples (4, 8, 4, 4 cases at
  n=2, 3, 4, 5). The log lists complete C and Q coefficient vectors from
  weight zero through their respective last terms. C is computed from
  the ideal and compared against (4). Q here uses (49). The separate
  integer matrices use the larger base through q+1, giving 337 weights.
* small201 uses the integer matrix routine from simultaneous201 in
  degree M, without the base swap. M=2..7, H=2..8, gcd=1,
  (M-1)(H-1)<=32, 1<=n<=M+1, q>0. It checks (34) and compares
  (36) with all 1,979 weights through the first-tail socle bound for
  119 triples. It reuses Gaussian code from alternating201.
* alternating201 compares the recursive bounded sum to (36) for
  M=3..27, H=3..22, 2<=D<=M, (D-1)H>M. Of 6,398 tests, 3,849
  are coprime. For these it also checks (34), the formal reversal
  of (49), its first term or vanishing, and the count (52).
  The formal tests include triples outside the pure-gap hypotheses.
* derivative201 computes the cokernel using the Taylor quotient,
  centered image and actual derivative matrices over the rationals.
  The nine cases in the script cover both degree orders, D=3..6 and
  an empty sum. They compare all 277 weights to (50) after clearing
  the divisor. They do not use (49) to compute the ranks.
* border201 computes the derivative in centered coordinates for
  (M,H,n,p,q)=(9,10,2,6,11), where the j=3 term of (50) occurs.
  The reduction uses the dimensions in (46) and the kernel identity
  (48). Neither (49) nor (50) determines a pivot. All 60 entries
  agree with simultaneous201, including 13 trailing zeros. Only this
  extra derivative test uses the prime field of order 1,000,003 in
  the standard replay. To repeat it over the rationals, separately
  run the command below and compare stdout with results/border201.log.

      python -B code/border201.py --rational

* depth201 solves simultaneous monic equations using integer ranks in
  25 coprime pairs, 3<=e<=6, e<m<=21, (e-1)(m-1)<=46, em-e-m>m.
  It considers every pure gap q>m in this range, counting p=0 once.
  The 425 systems make 850 rank calls. One polynomial must meet all
  residue equations. No pairing or dimension formula enters these ranks.
* orbits201 enumerates 38,178 orbits for 2<=M<=15, 2<=H<=11,
  gcd=1 and M+H<=19. It reconstructs the minima in (53), tests (54)
  and checks ungraded counts with 1<=n<M, nH>M. The 367 triples
  include 183 satisfying the pure-gap application with positive p.
* documents checks the manuscript, metadata, displays, worked
  examples, transcripts and distributed PDF. Nine cokernel vectors agree with
  simultaneous201, eight from derivative201 and one from border201.
* tamper201 exercises the inventory, synchronized displays and example
  checks with deliberate changes in memory, including changes made
  simultaneously to both languages.

The scripts share mathematical definitions. The cokernel calculations
share the Taylor presentation or pairing results.
Agreement of computations does not replace a review of those results
or of the marked-root filtration. The bibliographic comparison with
Birkhoff's formula uses [3], arXiv version 3, Proposition 2.15.

## Optional component and depth check for degree four

The standard replay verifies the two files for this calculation by SHA-256.
It requires no SymPy installation. For a fresh calculation run

    python -m pip install sympy==1.14.0
    python -B code/components201.py

Compare the three lines with optional/components201.txt. The columns after
M and n are the number of prime components, the size of a reduced
Groebner basis, the module rank and the length modulo parameters.

Center Z by translation. The T^3 coefficient of the remainder of Z'g
determines g4. Over the rationals the code computes the kernel of each
parametrization in (10) by elimination and compares the intersection
with the ideal of the two remainders. Pairwise tests exclude containment.
The graphs are polynomial rings. The code checks how to recover the
extra integral coordinate rationally for the two graphs that need it.

Use weight parameter zero in (9) and the three forms z2+g2, z3+g3,
z4+g1^4 of weights 2, 3, 4. Finite quotient length implies that the
centered ring is finite over the algebra on these forms. Dimension three
makes them algebraically independent on each component. For each
polynomial normalization, divide 24 by the product of its three variable
weights to get the rank over the parameter ring. This follows by
comparing leading poles at 1. The ranks are 1, 12, 6, 12, 4 for
1111, 211, 22, 31, 4 respectively. Birationality and reducedness let
us add these ranks. For n=2,3,4 the totals are 19,31,35. Direct counts
of standard monomials modulo the parameters give the same lengths.
Graded Nakayama gives a surjection from a free module of the same rank.
Its kernel is torsion-free of rank zero, hence zero. The centered rings
are free over the parameters and Cohen-Macaulay. Adjoining the translation
coordinate preserves this property. This calculation covers only M=4.

## Optional Taylor calculation for the first subtraction

The following additional run uses the Taylor coordinates of derivative201
on the extra example from page 27. It is separate from the nine standard
Taylor cases. This run can take substantially longer than the full replay.
From the extraction root run

    cd code
    python -B -c "import derivative201; derivative201.check(9,10,2)"
    cd ..

The Taylor calculation over the rationals verifies the commuting
multiplications and checks (50) only after the derivative ranks have
been computed. Its 60 entries agree with the centered calculation over
the rationals and modulo 1,000,003. Here is its one-line stdout.

    M H n p q 9 10 2 6 11 weights 60 total 978 Q 0,0,0,0,0,0,0,0,0,1,1,2,3,4,6,8,11,14,18,22,26,31,36,40,46,49,53,55,58,57,58,55,53,48,45,38,34,27,23,17,14,9,7,4,3,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0

SHA-256 of this stdout, including the final LF and no indentation

    9f5f06d9d171da92470e82c191aff07719cfef0684251c9dd42a7734fc3bf40e

## Optional PDF comparison

Copy paper.tex into a separate empty directory. Run the following
command three times after setting the environment variables once.
The reference run used pdfTeX 1.40.26 with Palatino fonts.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.201_EN paper.tex

From the extraction root, substituting your actual build path, run

    python -B code/documents.py ../build/GST_v3.201_EN.pdf

This compares text, external links with coordinates and RGB pixels at
100 and 200 dpi on all 28 pages. Add --strict for byte equality with
the reference build, which depends on the TeX installation. A different
pdfTeX or font version may change the byte digest while leaving the
tested pages identical. The distributed PDF includes storage metadata.
The two digests below identify the reference build and the supplied PDF
separately.

Typeset PDF SHA-256

    9bc21f3aa67a5b0d54c4684a3e211ed9268a53ae5f0106a0853da232a65d542f

Distributed PDF SHA-256

    48dcbcbbd38d20d348dde3c47d7c21f0fb21d1099caa0b5d99acad84c9abe266
