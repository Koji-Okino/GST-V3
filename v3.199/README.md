# Generative Structural Theory v3.199 — Differentiating Multiplier Ideals and the Eleventh Laurent Coefficient

Preprint · 31 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25788243  
Series repository https://github.com/Koji-Okino/GST-V3

This preprint has not undergone external peer review. Theorems 1 and 2 concern coprime
pure gaps. The first computes a minimal generating set for a cokernel.
The second proves optimality of the derivative construction when the
other generator is at least twice the pure index. General optimality
remains a conjecture. Theorem 3 proves the coefficient criterion through
eleven in the coprime case. Theorem 4 uses Theorem 3 to extend the
noncoprime criterion through e minus e/d plus eleven, in particular
through index 24. All coefficient claims require h < e and a gap q > m.

## Scope of the revision

Equation (19) now includes all positive indices. In particular it reaches
H minus one when this exceeds 2p. The example (11,6,3,16) is checked
through weight 16. The 12 examples now cover 124 weights. The proof
specifies the boundary values before differentiation, the exchange of
rectangle factors in (34)–(35), the conductors for (51)–(52), and the
subtraction in (54). The conclusions and the four files of signed
minors are unchanged.

For (47) a third test evaluates all the polynomials at 144 fixed points
modulo 1009. This changes the method of constructing the matrix. The
three tests share the specification of the rows and use FLINT for rank.
At index eleven the two full runs verify selected minors on 2,175,135
inputs each. Common-prime comparison of every matrix entry covers the
11,826 specified inputs only. The top weight conjecture for M < 2p
and exploratory index twelve counts are outside the proof.

The source headers credit rank9.cpp and other9.cpp from GST v3.197.
These are implementation credits. The code here is self-contained
apart from the dependencies below. No additional theorem from that
version is used. The eight references list the proof dependencies.
During preparation an expected DOI in the bibliographic checker was
corrected. The first citation is v3.198, DOI 10.5281/zenodo.25788211.
The metadata header carries the separate DOI of the present paper.

## Reproduction

Start with a clean extraction. Preserve file contents, including LF endings.
Use Python 3.12 with assertions enabled, a C++17 compiler (GNU g++ by
default, override with CXX), python-flint 0.9.0 and PyMuPDF 1.26.6.
Compile with optimization and assertions. The driver adds -march=native
on AMD64. TeX is optional. From the extracted root run

    python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python -B code/replay.py --full

To compare a copy of the archive stored outside the tree, use

    python -B code/replay.py --full --archive ../GST_v3.199_distribution.zip

The package has 44 files, including SHA256SUMS.txt with the other 43
digests. The 12 checks compare outputs with results/*.log, normalizing
Windows CRLF on output. Set GST_STREAMS to 1 for serial script execution
(default 2) and GST_RANK_JOBS from 1 to 8 for compiler-produced rank
workers (default 8). The full run recomputes over four million signed
minors and may take tens of minutes depending on the machine. Allow 1 GB
of temporary disk space in addition to the extraction. A per-process
1.65 GB address-space ceiling is applied where supported by limit.py in
the driver and inherited by children. This is not a measurement of peak
memory. Use a separate process-tree limit if needed. No network access
is needed once dependencies are installed.

## Checks and data

All TSV tables are headerless decimal integers with LF endings.
The numbering of equations is shared by paper.tex and PROOF_ja.md.

* pure199 checks the differentiation cokernel and boundary relations
  in the centered presentation, including small positive gaps below m
  for the algebraic tests. See (7)–(24).
* depth199 recomputes the factorial-scaled centered moments (29).
  data/depth.tsv records e,m,q,r,k,n,predicted depth,column rank.
  The rank lower bound at the predicted depth is modular.
  direct199 works over the rationals in the defining quotient for
  the q at most 20 subset and reads the first seven columns.
* screen199 checks both enumerations and the digest of the ordered
  inputs. ELEVENTH.md gives the reductions, arithmetic and proof
  data format. first199 and second199 recompute all entries needed
  for both fields, verifying the input digest, masks or selected rows,
  signed determinants and nonvanishing. sample199 compares both paths
  at a common prime on a subset. moments199 uses direct shifted
  contractions and integer lifts on all six rows through weight 70.
* independence199 checks two enumerations and two coefficient matrices and one evaluation matrix for
  the finite part of (47). The symbol Q=0 in code denotes the case where
  the Q block has no rows. separate199 checks every exceptional test in
  data/separate.tsv with two quadratic tables. The fields are
  s,H,M,Q,I,J,l,integer value for the positive elementary sign, as in
  (50)–(55). All conductor failures in the stated superset are retained.
* documents checks metadata, reference strings, PDF text and links,
  equation tags, counts and selected numerical assertions.
  tamper199 perturbs each member and numbered display in memory.
  These tests concern consistency. They do not prove the cited results
  or establish independent peer review.

## PDF

The distributed English PDF was read back after storage. The stored file may include
additional provenance metadata. The reference TeX build used pdfTeX 1.40.26 with
the Palatino packages, SOURCE_DATE_EPOCH=1798675200,
FORCE_SOURCE_DATE=1 and TZ=UTC. In a separate directory containing
paper.tex, repeat the following command until cross-references stabilize.

    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.199_EN paper.tex

Back in this directory, compare the fresh file using

    python -B code/documents.py ../build/GST_v3.199_EN.pdf

This also compares every page at 100 and 200 dpi. Add --strict only
for a byte comparison with the original build. TeX distributions differ.

Original build SHA-256  
0a79620ba6554753fcd9b82586d52a9a72e32053acd007a86c8bf05acc717e20

Distributed PDF SHA-256  
9e2bdbbcdcc521ebb03bd2fbd19816fbafc2c03799a0604aed1f19d0af37b1fd
