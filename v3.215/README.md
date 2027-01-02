# Generative Structural Theory v3.215 — Generic Rank Series at Mixed Gaps for All Indices p >= 3

Final distribution | Preprint | 2027-01-02 | Koji Okino | SD Lab LLC

DOI 10.5281/zenodo.25865550

## Main results

For p >= 3, M >= 2p the entire generic correction is the infinite
boundary series at M = 2p and is zero otherwise (Theorem 1). Theorem 2
gives the boundary lower bound in rows 1 through H at every admissible
height and equality with the respective predictions in that interval
for H > C_p M^d_p. The constants are existential. Theorems 3 and 4
evaluate the partition bound and the generated dimensions in all
indices. Theorem 5 gives the least uniform starting row 6p+4 for
the parity lower bound. Theorem 6 determines the successive block
images and proves that the limiting ranks equal the generic ranks.

The formulas for the actual cokernel use the rank interpretation
only in the interval of (60). Possible exceptional heights, the
general tail and boundary flatness remain open.

- GST_v3.215_EN.pdf is the English preprint.
- paper.tex is its source. PROOF_ja.md contains the Japanese proof.
- ZENODO.md contains the registration text.
- code/ contains the checks. results/ contains their expected transcripts.


## Changes from the first draft

The six theorem statements, the lemma and all 68 numbered equations are
unchanged. Section 1 distinguishes the symbols used in different sections.
Section 2 derives the unrestricted partition sum from (17) by counting
one generator before counting pairs. Section 3 gives the bound for a
part of the tail. Section 5 identifies the regular lift used in (40).
Section 6 spells out how the two parity cases of (49) act after evaluation.
Section 8 restores the notation of (11) and explains why differentiation
separates the two ranges of lengths. The Japanese proof follows these
changes. Section 9 and the verifier include a new finite test of (49).

## Reproduction

Extract GST_v3.215_distribution.zip into an empty directory.
Use Python 3.12 with assertions enabled at its root. Preserve UTF-8 text and LF endings.
Keep build files, caches and the virtual environment outside that directory.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

For a byte comparison with the archive in the parent directory use

    python -B code/replay.py --full --archive ../GST_v3.215_distribution.zip

The verifier checks the inventory of 30 files, the 29 other files against
the manifest, eleven transcripts and the final state of the tree. The total
computation budget is 27,500,000,000 bytes. At most four groups run in
parallel. Use GST_STREAMS=1 to run them serially. On platforms offering
RLIMIT_AS the scripts request at most 1,650,000,000 bytes of virtual
address space per process. The reference system used Debian 13 and Python 3.12.16.
The verification workflow targets Ubuntu 24.04. Its Python minor
version, pinned packages and verification commands are used here.

## Proof and code map

Reference [1] supplies the rank interpretation, the general estimate,
the mass-derivative test and the specialization argument. Its finite
range calculation is not required. No earlier archive is needed at run time.

### Identities used in the proof

- tri215.py verifies the four tie cases of (26) and the telescoping
  identity (30) symbolically. bound215.py checks (32)-(35), including
  all seven possible zero patterns of d, u, v.
- seed215.py checks the pure layer, starting columns, ten zero borders,
  transition determinants and layer identity over polynomial rings.
- grid215.py uses an integer monomial implementation and FLINT to verify
  (51)-(54) and the borders by 733 determinant evaluations. The degree
  bounds are given in Section 9. The test grid includes values outside
  the geometric parameter range, since these are polynomial identities
  after removing scalar factors. Both methods assume (49) and its
  specified ordering. The grid method verifies the printed table (54)
  against independent integer evaluations.

### Additional finite checks

- mass215.py checks the unrestricted partition sum and the recurrence
  after (17) for n=0,...,18, clears denominators in (15) for n=0,...,14
  and checks
  (20)-(21) for p=3,...,20. It also compares (66) with direct translation
  nullities in 129 graded pieces for five pairs (M,p). This checks total
  dimensions, not individual lifts.
- graph215.py uses exact rational arithmetic at x=2/5 for 17,000
  partition cases with 6 <= M <= 20 and 3 <= p <= floor(M/2).
- jets215.py uses direct arithmetic in the truncated X,Y ring for
  p=3,...,12. It checks the initial vector, consecutive pairs, and
  4,830 operations on monomials both before and after conjugation.
- action215.py checks the step from (49) to (41). For every p=3,...,12
  and m=0,...,p, it evaluates the twelve formal inputs of (48) at l=2,
  including the parity factor at offsets 2m,...,2m+3. It uses the actual
  symbolic action in seed215.py. On the other side it constructs (42)
  with common scale p*((p-m)!)^2 and applies (41) to X,Y monomials
  directly, without (46). There are 12,240 exact comparisons, 9,360 on
  nonzero inputs. All 85 layers are included, with 1,440 comparisons at
  m=p. Another 10,200 checks compare formal columns with grid215.py
  on its domain (T only at even offsets). Five controls omit a term and
  require detection. These checks supplement the proof in Section 6.
- rank215.py expands (38) and applies the original transfer matrices
  as in [1], with S=X, V=-Y. It matches 520 ranks and 34,145 pivots
  modulo 1009, for p=3,...,22 and offsets 0,...,2p. No modular rank
  is used to justify the induction for arbitrary p.
- documents.py compares the two sources, registration data, transcripts,
  equation table, rank counts, sharp threshold, links and PDF. tamper215.py
  runs negative controls on copies in memory.
- limit.py and replay.py implement the resource guard and the main driver.

The prior version is the sole direct reference. Reproduction is separate
from peer review, novelty assessment, publication and hosted Actions.
The preprint and accompanying materials follow the series license,
CC BY 4.0. https://creativecommons.org/licenses/by/4.0/


## Rebuilding the PDF

Use a separate build directory containing a copy of paper.tex. The reference
uses pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) and URW fonts. Run the following TeX command
three times after exporting the environment.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.215_EN paper.tex

To compare a rebuild from the extracted archive root, use

    python -B code/documents.py ../build/GST_v3.215_EN.pdf

This compares extracted text, link rectangles, bookmarks and 100/200 dpi
RGB images. Add --strict to check the original typeset SHA-256 as well.
A different engine or font version may change build bytes. In that
case report the comparison and the hash check separately. The stored
standalone PDF differs in bytes from the original typeset file. The
archive contains the exact stored copy. Use the distributed digest
for that PDF and the original digest for a fresh reference build.

Original typeset PDF SHA-256
47a57786ffb57e2321cb8e9c29e37463dbf838335c62417c9f2f33eca08f864e

Distributed PDF SHA-256
12f845d6848f7d35edb481c3128fbd1caedbeb42fdb490e1789ede064ad02ce0
