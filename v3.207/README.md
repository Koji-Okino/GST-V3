# Generative Structural Theory v3.207 — Exact Loss for Non-Arf Semigroups and a Finite Test for First Differentiation

Final distribution · Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25830674  
Series repository https://github.com/Koji-Okino/GST-V3

## Reproduction

Run in a clean extraction with Python 3.12 and assertions enabled. The
reference environment is Python 3.12.16 on Debian 13. The package pins
and replay command match the saved GST-V3 verification workflow for
Python 3.12. Its hosted runner uses Ubuntu 24.04. Local tests used Debian.
No hosted run is claimed.
Use a clean extraction without extra files or Python bytecode.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

To compare all 31 members, keep the ZIP outside the extraction.

    python -B code/replay.py --full --archive ../GST_v3.207_distribution.zip

The manifest covers 30 files. Two workers reproduce eleven transcripts,
normalizing console CRLF to LF. GST_STREAMS=1 selects sequential runs.
The tree must remain unchanged. Where RLIMIT_AS is available, limit.py
caps each participating Python process at 1,650,000,000 bytes.

## Changes in the final distribution

The four theorem statements and 48 numbered displays are unchanged.
The proofs explain the logarithmic lift in Section 2, the conductor in
Section 3, the stable interval for (35), the joint image in (37) and the
weight calculation after (47). Sections 6 and 8 document three further
checks. The six original mathematical scripts and their outputs are
unchanged. The additional checks are internal and share the stated
algebraic models. They do not constitute external peer review.

## Reading the results

- strip207.py and finite207.py are required for Theorem 3. The first
  constructs 67 symbolic matrices in characteristic zero, including weight
  zero, then checks integer roots of reversed pivot and divisor polynomials.
  The second proves the other 19 cases using explicit modular upper bounds
  and the characteristic-zero lower bound. Its length column is the number
  of coefficients, including zeros. L is the vector space dimension.
- family207.py tests weighted counts and simultaneous quotient series.
  ideal207.py computes rational rank differences in the comparison ring.
  Both are checks of Theorem 1, whose proof uses no numerical extrapolation.
- positive207.py checks identities and the odd boundary. rectangles207.py
  tests the proposed higher-index series in 18 cases. It uses first
  admissible M above 2p for each p,H from 4 through 8 and length at most
  1600. General equality in (28) is open.
- base.py adapts the character and modular quotient methods of v3.206.
  All tests use program-defined inputs. The scripts use no online data.
  Outputs are under results/. See PROOF_ja.md for the parallel proof.
- documents.py checks equation bodies and numbering, both displays and
  transcript data, the bibliographic record, links and the delivered PDF.
  tamper207.py performs negative controls on copies held in memory.

## Second calculation of the symbolic lower bounds

minors207.py uses centered coefficients in place of power sums. It
builds the same rectangle from the multinomial theorem. Put v=1 and
let R_i be as in (31). In weight j the factor used is H^j j! times

    sum_{i=0}^j binom(H-i,j-i) (-R_1/H)^(j-i) R_i.

The series change is triangular by Newton identities. For each inner
weight the code checks polynomial orthogonality to every relation row.
No division by a specialized pivot is needed. Evaluation at a=-7 modulo
1000000007 only chooses row and column indices. The proof check uses
integer determinants at 0 through the degree bound, given by the sum
of the maximum degrees of the respective columns. Forward differences
recover V(a) exactly. For M=4H+4+s, form M^deg(V) V(H/M) in s. A strict
common sign of its coefficients rules out every zero on s >= 0.
This second route uses python-flint, as does strip207.py. It does not
use the first program's pivots, row normalizations or integer root finder.

The last three fields of each nonvacuous row of results/minors207.log
are comma-separated zero-based row indices, zero-based column indices
and all coefficients in ascending order after the shift. The rows use
lexicographic multiplicities of parts 2 through H. The column order
comes from projections() and dual(). There are 64 determinants and
2,132 signed coefficients. At weight one all three required bounds are
zero. The determinant test certifies lower bounds, which suffice by (30).

## Supplementary counts and centered images

cross207.py counts normalized stable sets via least representatives w_i
in each residue class modulo H. The set in class i is w_i + H N_0 with
w_0=0. The conditions for d=M and d=q are w_((i+d) mod H) <= w_i+d.
The cycle for d=M visits every class. The counts are compared case by
case with finite207 and rectangles207. Partitions of the genus through
14 enumerate all nonincreasing jump profiles. The log lists each of the
18 non-Arf semigroups, every failed tail, the new sums, its largest gap
and the result of the intrinsic test. Eight cases lie outside Theorem 1.

inner207.py computes multiplication matrices in the rectangle modulo
65521 for p=2,3,4 and H=4,5,6, taking the first admissible M at least
p(H+1)+2. It checks the quotient dimensions in every weight and uses
translated coefficients to test (43) and the two evaluated ranks at
K_* and K_*+3. These are finite checks of the arguments in Section 7.
The possible sharpening of the weight bound is left open.

Independent peer review is pending. The
assigned DOI in the metadata does not imply that a record is public.
The paper and verification materials use CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with the packages in the preamble. The reference build uses
TeX Live 2025/dev on Debian 13 with embedded Type 1 fonts, including
URW Palladio, Nimbus Sans, Nimbus Mono, Pazo Math and AMS fonts. The
base fonts use the URW download mappings from ps2pk35.map. A PDF using
substitute fonts may differ even when the text agrees. Check pdffonts
for embedding and inspect the TeX log for substitutions. Set the following
variables once, then run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.207_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.207_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the raw typeset hash. Exact bytes may change
with the TeX engine, packages or fonts. The default comparison requires
all content checks to pass even when a local PDF differs at byte level.
For byte-level reproduction, keep the job name, epoch and environment
above, and use --strict only with a fresh build. The distributed file may carry
additional storage metadata. The two SHA-256 digests are given separately.

Typeset PDF

    5c8a1d0ef544452ed10e1181b78ee6052f272a3f53b1019af95be3339b187563

Distributed PDF

    223b3ae9f3ee7865945a45cece44f19093559cd2793d7c58027bac3a61f53868
