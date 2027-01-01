# Generative Structural Theory v3.204 — First Differentiation and Simultaneous Polynomial Powers at Mixed Gaps of Index Sum Three

Final distribution · Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25820721  
Series repository https://github.com/Koji-Okino/GST-V3

## Reproduction

In a clean extraction use Python 3.12 with assertions enabled. The
reference run used Python 3.12.16 on Debian 13. The pins below match
the saved GST-V3 verification workflow for new versions. NumPy is optional
for these scripts. The saved workflow (SHA-256 below) targets Ubuntu
24.04. A local run verifies the commands and package versions only.

    74ef1910fc634ea96b1e4af3406e545cb9411b49b1b28362d7debc41cab87ad8  verify.yml

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

To compare the entire extracted tree with the original ZIP, leave the
ZIP outside the tree and adjust its relative path if necessary.

    python -B code/replay.py --full --archive ../GST_v3.204_distribution.zip

The archive has 40 files with 39 entries in SHA256SUMS.txt. Use an
unchanged clean tree with LF text and no bytecode caches or other files.
The runner uses two workers by default. Set GST_STREAMS=1 to run them
sequentially. Each scientific program uses the adjacent limit.py to cap
its address space at 1,650,000,000 bytes where supported. Run with -B.
All fifteen checks compare their output with the included transcripts.
Line endings on standard output are normalized for comparison.

## Research status and scope

This is the final v3.204 preprint. Theorems 1 and 2 cover
both mixed index pairs of sum three under the gap and coprimality
conditions in Section 1. The generator H has coefficient two in f-q.
The series restated as a conjecture in the v3.203 README is equivalent
to equation (3), since 1+x[H-2]_x=[H-1]_x. The proof uses
exact polynomial identities. The finite examples below have a different
role. The proof assumes the results cited in the paper and the correctness
of the arithmetic routines, including polynomial factorization over Q.

## Changes after review

Both theorems and all 54 numbered displays retain the mathematical
content of research draft 01. The abstract and registration text now
record the cases H=4, H=6 and M=5, and the conditions on stable sets.
Sections 2 and 4 clarify local notation and the derivative at a collision.
Section 5 proves (32) by taking two ideal quotients and spells out the
descent of the two tests. Section 7 addresses H=4 as well as H=5 in (50).
The Japanese proof uses one range marker throughout.

The calculation in nodes204 now exhausts the generator products without
a stopping rule based on the series of E. All 60 output vectors agree
with the draft. The direct substitutions in directkill include two new
boundary cases. Five new files implement alternate calculations, two
called within the original checks and three with separate transcripts.
The review and these computations are internal. The results have not
undergone independent peer review or a comprehensive novelty survey.

## Map of the checks

- top204 covers the low weights by two polynomial parameters, one
  polynomial parameter or integer matrices. It also checks the leading
  term of the reversed simultaneous series. Its helper cross_strip
  separately builds binomial rows and uses Bareiss elimination for all
  224 selected univariate minors, comparing every coefficient. For
  t=s/N it clears denominators and bounds positive integer roots by
  dominance of the leading term. The largest cutoff is 1024. Below
  the individual cutoffs there are 16800 admissible tests counted
  with weight and minor. The full-matrix upper bounds, the finite
  ranks and the two-parameter test in Section 3 still use top204.
- transverse204 and early204 give the untruncated rank and the two
  inner coefficient tests. Their local variables a,c stand for the
  paper's c,d. The two final interpolation determinants each use
  106 times 226 integer evaluations. Inside early204, cross_early
  rebuilds the 15 minors in (25)-(27) by closed power sums and
  symbolic elimination. Both weight-15 determinants have bidegree
  (105,211), within the bounds (105,225). Their coefficient maps
  match exactly (8697 and 8639 terms). Six Sylvester determinants
  give a second test for the exceptional parameters. After removal
  of inadmissible linear factors, the residual forms have no projective
  root modulo the indicated primes. A rational root in lowest terms
  would give a nonzero solution after reduction modulo every prime.
- cert_inner integrates the full interval by Taylor expansion in free
  moments, verifies the primitives and the branch derivatives and
  recovers all six identities of (24) by fraction-free elimination.
- tail204 and cross_tail use the same matrices for eleven minors.
  The determinant algorithms differ. These tests and kill204 use a=H/M
  and h=H. The two matrices in the lifting argument are included in
  kill204 along with the three vectors and the four nonvanishing tests.
- cert_tail rebuilds the eleven matrices from shifted roots, paths in
  (40) and inverse translation. A division-free Berkowitz recursion
  compares their signed determinants with explicit products.
- cross_kill reconstructs both branch restrictions and computes the
  three kernel vectors by exterior products before column normalization.
  It rechecks every column, the two signed minors and the four
  transverse determinants. Integer divisor tests in both M and H
  exclude exceptional parameters. It uses (40), (50) and the same
  choices of rows and columns. These checks share FLINT arithmetic.
- directkill uses the witness coefficients of kill204. It checks inner
  expansions and derivatives by direct rational substitution in five
  cases (340 coefficient evaluations and 210 branch derivatives).
  The columns in Section 7 are numbered after removing zero columns.
- nodes204 computes all weights for 60 oriented pairs using the free
  module of v3.189. All products contribute to each matrix. Pivots
  modulo 1000003 provide independent rows. For a nonmaximal rank
  a full rational right kernel annihilates the entire matrix. The
  dimensions of E from v3.203 enter only after the rank calculation,
  through (6). This test still depends on those two earlier results.
- laurent204 adapts the v3.202 Laurent construction. It differentiates
  the common kernel in the free monomial space and computes the
  simultaneous ideal separately in five cases.
- stable204 reads the nodes204 and laurent204 reference transcripts.
  It recomputes 225 series by the explicit formulas, compares these
  data vectors, and counts upper sets by the gap recursion from v3.203.
  A second count uses (35)-(36) of v3.202. It builds lists of H
  nonnegative entries summing to M with every adjacent sum at most
  M-3, including the last and first entries. Dividing by H counts
  cyclic orbits because the generators are coprime. Both counts
  agree at all 225 pairs. Formula evaluations are distinct from
  direct ring computations.
- documents checks the two sources, metadata, transcripts, PDF contents
  and literal ASCII command. tamper204 tests rejection on in-memory edits.
  The checksum list protects against accidental changes. It is unsigned.

No external data or C++ compiler is needed during replay. The ZIP has
an English paper and source. PROOF_ja.md contains the Japanese proof.
The series repository link does not certify publication of this version
or a hosted Actions run.

## Distribution and repository

Extract the 40 files directly into v3.204/ in GST-V3 with original
filenames, directory structure and LF line endings. Keep the archive
outside the version directory. The paper and verification materials
are licensed under Creative Commons Attribution 4.0 International
(CC BY 4.0). https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with Palatino and the packages in the preamble. Set the following
variables once, then run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.204_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.204_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the raw typeset hash. Exact bytes may change
with the TeX engine, packages or fonts. The distributed file carries
additional storage metadata. The two SHA-256 digests are given separately.

Typeset PDF

    20b4a1a4315827b39b60642566103f593fde306001886992b69efea0529bd96b

Distributed PDF

    3ef6fe12866ac0e6ee84d4de0c837ec06f7b7df585ad8cd98371fb7b61c257d4
