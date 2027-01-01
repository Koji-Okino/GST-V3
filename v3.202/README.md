# Generative Structural Theory v3.202 — Higher Divisibility Conditions and Differentiation at Mixed Semigroup Gaps

Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25816289  
Series repository https://github.com/Koji-Okino/GST-V3

## Reproduction

In a clean extraction use Python 3.12 with assertions enabled. The
reference run used Python 3.12.16 on Debian 13. The pins below match
the saved GST-V3 verification workflow for v3.202. NumPy is optional
for these scripts. The saved workflow (SHA-256 below) targets Ubuntu
24.04. A local run verifies the commands and package versions only.

    74ef1910fc634ea96b1e4af3406e545cb9411b49b1b28362d7debc41cab87ad8  verify.yml

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

To compare the entire extracted tree with the original ZIP, leave the
ZIP outside the tree and adjust its relative path if necessary.

    python -B code/replay.py --full --archive ../GST_v3.202_distribution.zip

The archive contains 22 files, with 21 hashes in SHA256SUMS.txt. The
checker expects exactly these paths and unchanged LF text files. Keep
temporary files outside the extraction. It checks the hashes before
execution, compares the seven regenerated transcripts with results/
after normalizing CRLF on stdout and checks file contents afterwards.
As with any manifest, compare the ZIP digest with a trusted source.
The scripts need no network access and use no C++ compiler. Two streams
run by default. Set GST_STREAMS=1 for serial replay. Where RLIMIT_AS is
available, each Python process has an address space limit at most
1,650,000,000 bytes. Only the printed mathematical results enter the logs.

## Manuscript and scope

The English PDF, paper.tex, PROOF_ja.md and ZENODO.md give the paper,
source, Japanese proof and registration text. This is the final v3.202 preprint.
The arguments have not undergone external peer review. Sections 1–5
separate the independent monic scheme, a variant allowing the leading
coefficient to vary, and the simultaneous power quotient. The nilpotence
indices in radical202 concern the variable leading coefficient.

Section 6 treats all coprime mixed gaps above the larger generator.
Theorem 5 computes a single final differentiation. Theorem 6 in Section 8
also gives the first differentiation in the family i=j=1. Equation (37)
is proved here for that family only. The general mixed cancellation depths
and the mixed twelfth Laurent coefficient criterion are still open here.
The two prior results used are the pure presentations and pairings of
v3.201 and the cusp presentation and series of v3.187, Theorem 3.

## Changes since the first manuscript

Equation (11) now displays the full convolution. The discussion of
(40) specifies the range of M/n. Page 6 works out the single atom
(M,H,s,n)=(3,2,3,5) explicitly. The proof of Theorem 6 spells out
the cubic diagonal condition and the separation of the axes in (52).
For the next differentiation problem, page 33 distinguishes the two
branches for i+j=3 from the three possibilities when both indices
are at least two. The six theorem statements, the conjecture scope
and the original finite samples are unchanged.

## Verification map

Every study runs separately from the extraction root with
python -B code/NAME.py. The mathematical assumptions shared by the
calculations should be considered when interpreting agreement.

* atom202 constructs both monic remainders in (7) without using (10).
  For 2<=s<=n<=9, 1<=r<=n an atom, h<=5, direct integer ranks after
  linear elimination give 83 full series, 420 matrix weights and 397
  coefficients. The log also gives the terminal weight and length.
  The example on page 6 is checked separately by a rational Groebner
  basis of the two original remainders, with the center removed.
* radical202 computes ideals by elimination over the rationals, checking
  incomparability, intersection, both inclusions and minimal nilpotence
  index. Its 25 cases use M=2,3 with s=2,3 and s<=n<=sM, then M=4
  with s=2 and n=2..6 or s=n=3. A remains a variable. Translation
  splits off one center.
* terminal202 first treats 5<=M<=25, 4<=H<=25, coprime, 3<=n<=M-2,
  2<=s<n, nH-sM>max(M,H). It groups 14,164 parameters by 283 ordered
  pairs, checking 5,522 weights using the two Taylor branches. The
  second method constructs the defining Laurent equations by exact
  integer matrices for all coprime e<m with (e-1)(m-1)<=36 admitting
  a mixed gap above m. It verifies the final step at 78 weights for
  eight pairs and the first step at 218 weights for 13 gaps. In rows
  marked First, B, E and Q are the vectors for B, E_1 and Q_1, including
  zeros through S. The vector C ends at its last nonzero entry. The
  first residue uses the full socle weight f+1, including w=S.
  An earlier development run omitted this endpoint. The distributed
  code and all reported totals include the corrected endpoint.
* mixed202 builds the two tails by rational homogeneous reduction with
  the smaller base degree. Neither the orbit count nor the genus sets
  the stopping point. For (e-1)(m-1)<=54 it treats all 66 mixed gaps
  above m and checks 2,116 coefficients in complete vectors, with 1,133
  weights compared against larger-base integer matrices. Cyclic lists
  are checked both by window sums and directly by minima. In the 19
  cases i=j=1 it tests (43) against 613 coefficients. In this log the
  complement is i e + j m. A separate genus test uses the larger bound
  180 and checks (38)–(40) in both orientations of 2,491 cases.
* minors202 verifies the seven identities in (51) as polynomials over
  the integers. It computes the rows by convolution of (49) and, in
  a second implementation, by centering raw moments in four variables.
  Determinants by fraction-free elimination and by signed subset
  expansion agree. The log signs refer to the products in products().
  The calculations establish polynomial identities. The nonvanishing
  argument, propagation and passage to the quotient are in Section 8.
  A third check recovers the signed determinants at 7,497 integer
  evaluations counted across the seven identities. The triangular
  interpolation bound is explained in the code. The checks use the
  same table. The cubic coefficient and the substitution in (54) are
  checked symbolically. These are internal checks.
* documents compares the 56 numbered equations, header and registration
  fields, series, numerical summaries and distributed PDF. It also
  compares the 269 coefficients of the 13 overlapping C vectors.
* tamper202 exercises the inventory, display, metadata and summary
  checks by editing in-memory copies, including simultaneous display
  changes in English and Japanese.

## Distribution and repository

Extract the 22 files directly into v3.202/ in the GST-V3 repository.
Keep the archive outside that directory. The paper and verification
materials in this distribution are licensed under Creative Commons
Attribution 4.0 International (CC BY 4.0).
https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with Palatino and the packages in the preamble. Set the following
variables once, then run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.202_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.202_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the raw typeset hash. Exact bytes may change
with the TeX engine, packages or fonts. The distributed file carries
additional storage metadata. The two SHA-256 digests are given separately.

Typeset PDF

    221e3f0e07d1c67b2f7df0c7c53519962ea0de84e50eb6799dbc116ea9fdf80e

Distributed PDF

    2b4945173a8c22df34649b2f3f0f1252b506a31606ebc82d37496fd035d11d70
