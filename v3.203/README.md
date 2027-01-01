# Generative Structural Theory v3.203 — Penultimate Differentiation at Mixed Gaps and a Determinant for Stable Sets

Final distribution · Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25820714  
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

    python -B code/replay.py --full --archive ../GST_v3.203_distribution.zip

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

This is the final v3.203 preprint. The English PDF and paper.tex are accompanied by
PROOF_ja.md and registration text in ZENODO.md. This package reports
internal mathematical checks. It has not undergone external peer review.
Theorem 1 concerns a single derivative from the penultimate source.
It does not determine the full iterated cokernel or the first step at
index sum three. The top component has dimension two for S = {4}.
Section 5 counts stable sets, including the first mixed family. Equation
(48) is an equivalence. The general assertions in (50) are conjectures.

## Changes after review

The final preprint retains all five theorems and all 50 numbered
equations. Page 23 prints the command verbatim on its own line.
The text check requires both ASCII hyphens in the extracted PDF.
The abstract identifies the top component for S = {4} and states when
the correction is zero. Sections 2 and 5 clarify the local meanings
of h and D. The replacement minor at (7,8) is unchanged. Page 22 adds
a direct check on the partially ordered set of gaps. The exploratory
data discussed below are separate from the paper's theorems.

## Reading the checks

* minors203 multiplies the entries in (23) and uses exact fraction-free
  elimination for the five determinants in (26). Output columns give
  weight, matrix size and number of nonzero terms.
* grid203 derives the moments by binomial translation and uses integer
  matrices on triangular interpolation grids. The table of selected rows
  and the products being tested come from minors203. The two checks
  share those inputs. A different minor at (7,8) is computed in both
  orders using the scaling specified on page 11.
* jet203 checks raw restrictions, the recurrence, the centered lift and
  the pure quotients. Integer matrices use the defining coefficients.
* laurent203 computes the joint ranks in (3) for all cases of (1) with
  F <= 50. The vectors E,H,G,Q give the source, target, centered image
  and one-step defect from weight zero, retaining terminal zeros.
  The all-tail comparison for F <= 36 uses the same coefficient ring
  and Laurent expansion. See the module docstring for details.
* torus203 implements the Euler recurrence from (43), the finite sum,
  direct orbit enumeration and a signed integer digit extraction for
  nine cyclic determinants. It also counts upper sets directly from
  the semigroup gaps in all 921 cases with F <= 128. Each count is
  compared with the lattice recurrence before the sum is recorded.
  With h[0,0]=1, compute (a+b) h[a,b] as the sum of
  -D binom(u+v,u) h[a-u,b-v] over nonzero lattice points (u,v)
  in [0,a] x [0,b]. Use h[M,H] in (41).
* documents compares 50 numbered displays in both languages, checks
  registration fields and summaries, tests (38) and the simplification
  in (48), and inspects all pages. It also accepts fresh PDF builds.
* tamper203 uses in-memory edits to test the file inventory, displays,
  metadata and transcripts, including simultaneous bilingual formula edits.
  It tests single, missing, non-ASCII and separated hyphens in the command.

These are reproducibility checks. Different algorithms use shared
definitions, and the finite lists alone do not establish the theorems.
The repository URL identifies the series. No hosted run is asserted.

## Exploratory data for the next step

This supplement concerns the first derivative at i+j=3, outside the five
theorems. Orient the generators so that f-q=M+2H. The final block of
results/laurent203.log gives M, H, q, dim B_q, dim Q_1 and the coefficients
of Q_1(x) from weight zero, where Q_1=J_1 / partial I(q). It covers all
19 cases with F <= 50, a subset of the 34 cases above. The program
computes 442 output weights, including trailing zeros. It uses I(q)
as source and checks the target against the source of the penultimate
calculation. Both steps share the same Laurent matrices and pairing.

The following simplification is algebraic. In Okino, K. (2026), GST
v3.189, Theorem 3, equation (30), DOI 10.5281/zenodo.25757894, set
the coefficient of H to 2. The coprime generators satisfy q=MH-3H-2M>0.
The quotient called C there is B_q here. Its dimension is

    2 binom(H+2,2) + (M-3) binom(H+1,2)
      = (M-1) binom(H+1,2) + 2H + 2.

Thus (48) gives dim C = L_Gamma if and only if dim Q_1 = 2H,
with C now the simultaneous quotient.
The equality dim Q_1 = 2H remains a conjecture in this family.

All 19 computed vectors match this candidate series, using [n]_x as in Section 1.

    Q_1(x)  ?=  x^6 + x^8 + x^10 + x^12 + (x^7 + x^9)[H-2]_x

The candidate was inferred from these data. Reproducing them is a
consistency check on the observed pattern. A proof is still needed. Its value at one is 4 + 2(H-2) = 2H.

## Distribution and repository

Extract the 22 files directly into v3.203/ in the GST-V3 repository.
Keep the archive outside that directory. The paper and verification
materials in this distribution are licensed under Creative Commons
Attribution 4.0 International (CC BY 4.0).
https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with Palatino and the packages in the preamble. Set the following
variables once, then run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.203_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.203_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the raw typeset hash. Exact bytes may change
with the TeX engine, packages or fonts. The distributed file carries
additional storage metadata. The two SHA-256 digests are given separately.

Typeset PDF

    f23c9a9e74bb817df6609f0dda190a556b6bc6a801d524419eb226b5de433568

Distributed PDF

    de68f86f61dc30bb03e1144a86c7b43f3205d2566485be8c2d7f0f1aee5a3de8
