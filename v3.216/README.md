# Generative Structural Theory v3.216 — Rank Preservation in All Weights at Admissible Heights and Explicit Block Lifts

Final distribution | Preprint | 2027-01-02 | Koji Okino | SD Lab LLC

DOI 10.5281/zenodo.25865578

## Results and scope

Theorems 1 and 2 in GST_v3.216_EN.pdf give all-weight rank preservation at all
admissible heights and a sufficient arithmetic test for other real or
complex splits. Combining (5) with [1, Theorem 6] gives
r_k(M/H) = r_k^* = r_k^0 for all k >= 0. Proposition 1 propagates equality of the graded dimensions
of the ideal image from degrees through 2M+3. A finite test of the total
ranks alone is not asserted. Theorem 3 determines the actual correction
through series weight H-1 only. The general tail and boundary flatness
remain open. Theorems 4 and 5 give explicit lifts for square-zero collisions
and a shuffle product description for all positive block cutoffs.

The source is paper.tex. PROOF_ja.md contains the Japanese proof.
ZENODO.md contains the registration data. The references give the
generic formula and the link to the cokernel [1], Jack identities [2]
and the separate height-four theorem [3]. No external files are required
by the verification after installation.

## Changes from the first draft

Sections 1–7 retain the five theorems, three lemmas, one proposition and
equations (1)–(72). Section 1 defines the limiting model and distinguishes
two kinds of exceptional splits. Sections 2–4 clarify the nonintegrality
hypothesis, the source of Jack duality and the restriction for a negative
rational mass. Section 7 specifies both spaces in zero variables.

Section 8 gives an exact example for p = 3, M = 6 and c = 4/3 or 5/3.
These two values exchange the special positions. They satisfy the
nonintegrality hypothesis and fall outside the admissible-height result.
Equation (73) explains the first rank drop in weight 15 by a Laurent
coefficient. The moment and elementary computations agree on a deficit of
one. The missing leading term has order nine. Hence Proposition 1 would
fail with a uniform cutoff of 2M+2 in place of 2M+3. This leaves the
optimal arithmetic condition of Theorem 2(ii) open.

The seven mathematical programs retain their earlier checks. The extra
calculations below are part of the same nine transcripts. The finite
example uses exact rank certificates. The general proofs in Sections 1–7
do not depend on any computed rank.

## Reproduction

Extract GST_v3.216_distribution.zip into an empty directory.
Use Python 3.12 with assertions enabled at its root. Preserve UTF-8 text and LF endings.
Keep build files, caches and the virtual environment outside that directory.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

For a byte comparison with the archive in the parent directory use

    python -B code/replay.py --full --archive ../GST_v3.216_distribution.zip

The verifier checks the inventory of 26 files, the 25 other files against
the manifest, nine transcripts and the final state of the tree. The total
computation budget is 27,500,000,000 bytes. At most four groups run in
parallel. Use GST_STREAMS=1 to run them serially. On platforms offering
RLIMIT_AS the scripts request at most 1,650,000,000 bytes of virtual
address space per process. The reference system used Debian 13 and Python 3.12.16.
The verification workflow targets Ubuntu 24.04. Its Python minor
version, pinned packages and verification commands are used here.

## Proof and code map

- propagation216.py derives (46) from (40) and applies (47)–(48) through
  order K+2 over Q(p,D,a,K) to check (53) without (49)–(52). It assumes
  the normalized shape proved in Section 5. The second symbolic check
  compares (52) and (53) and two local identities from (51). It also
  evaluates 33 full polynomial examples and tests nine ideal memberships.
- jack216.py obtains Jack functions by rational orthogonalization and
  tests vertical strips, translation, the kernel and the column shift.
- short216.py uses elementary generating functions to check the raw and
  centered ideal images through degree 2M+3 at three splits. The Gram
  matrices are evaluated over Q. Two additional controls give raw
  dimensions 65 against 66 and centered dimensions 20 against 21 in
  degree 15 after equality in every lower degree. A separate expansion
  in relative coordinates tracks the rank modulo successive powers of
  delta. In degree 15 the dimensions for orders 4 to 9 are 41, 11, 7,
  4, 2, 0 at both exceptional masses. The last entry is 1 at 6/13.
  The leading term at order nine is tested modulo delta^10.
- ranks216.py tests the full moment ranks on a grid modulo 65521 and the
  excluded equal split over Q. A separate exact grid checks all weights
  0–15 at c = 4/3, 5/3, 6/13. It verifies the determinants in Section 8,
  derives all 41 coefficients of the relation in (73) by Newton's
  recurrence and tests the primitive vector on both exceptional grids.
- extension216.py uses the preceding two scripts and scaled moments at
  the auxiliary split 4/5,11/5. It compares degrees beyond the hook range
  with Theorem 2(ii). These three extra weights are counted separately.
- lift216.py checks the graph factors, normalization and power-sum
  substitution and expands small polynomial lifts over Q.
- wick216.py checks the sign sum and auxiliary matching exclusion with
  rational examples. The general argument is given in Section 7.
- documents.py compares the numbered displays, metadata, study logs,
  rank counts by series arithmetic, PDF, links and bookmarks.
  tamper216.py runs negative controls on in-memory copies.
- limit.py and replay.py implement the resource guard and main driver.

The results/ directory contains expected output. Replay compares stdout
after normalizing CRLF to LF. The manifest uses the original file bytes.
Hosted Actions, external review and a comprehensive priority search are separate from these checks.
The preprint and accompanying materials follow the series license,
CC BY 4.0. https://creativecommons.org/licenses/by/4.0/

## Rebuilding the PDF

Use a separate build directory containing a copy of paper.tex. The reference
uses pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with URW Type 1 fonts,
Pazo Math and AMS fonts. The reference build used a local pdflatex
format with English hyphenation and the TeX Live ps2pk35 font mappings.
Run the following TeX command
three times after exporting the environment.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.216_EN paper.tex

To compare a rebuild from the extracted archive root, use

    python -B code/documents.py ../build/GST_v3.216_EN.pdf

This compares extracted text, link rectangles, bookmarks and 100/200 dpi
RGB images. Add --strict to check the original typeset SHA-256 as well.
A different engine or font version may change build bytes. In that
case report the comparison and the hash check separately. The stored
standalone PDF differs in bytes from the original typeset file.
The archive contains the stored copy. All pages agree in text,
link rectangles, bookmarks and raster comparisons at 100 and 200 dpi.

Original typeset PDF SHA-256
539fb362291b29ae612316db09bc97c0c8c5b05c0b32323a5fe18609eaaeee28

Distributed PDF SHA-256
fbdd86e75c4b9e74845eb87e6b921d6da880b3a3e1f7a8760b9f75ce47841716
