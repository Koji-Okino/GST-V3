# Generative Structural Theory v3.214 — Mass Derivatives and Rank Series at Mixed Gaps

Final distribution | Preprint | 2027-01-02 | Koji Okino | SD Lab LLC

DOI 10.5281/zenodo.25860691

## Main results

Theorem 1 gives a sufficient starting row weight 6p+6 for the predicted
boundary lower bound through H. Theorems 2 and 3 determine the first
odd mass derivative at the unsplit point over Q(c) and the exact ranks
on the split clusters. Theorems 4 and 5 determine the generic rank series
for 3 <= p <= 20. Theorem 6 gives a single exceptional set for all weights
at fixed M,p. For these eighteen values of p, every sufficiently large
admissible height gives the predicted correction through series weight
H-1. The threshold in Theorem 6 is not computed. The general tail is open.

- GST_v3.214_EN.pdf is the English preprint.
- paper.tex is the English source. PROOF_ja.md contains the Japanese proof.
- ZENODO.md contains the registration text.
- code/ contains the checks. results/ contains their expected transcripts.

## Changes from the first draft

The six theorem statements and all 58 numbered displays are unchanged.
Section 1 identifies the local notation. Sections 2 and 5 explain the
weight budget in the interpolation argument and how the partition
bound propagates. Section 6 spells out the two steps from a modular
minor to a minor over the split mass field.

Section 7 makes a limitation of (56) explicit. Its polynomial Q_p is
the leading coefficient in c of a two-parameter exception polynomial.
At M = 2p, the rank at 4p+5 drops, so Q_p(2p) = 0. Thus H does divide
Q_p(2p) for every H. The separate sufficient test there, and at every
other integer root in range, uses the leading coefficient of E_{M,p}.
The resulting nonzero integer for each M is a piecewise function of M.
The polynomial height bound for agreement with the generic ranks in
(55) applies for every fixed p >= 3. The explicit series in (56) still
uses 3 <= p <= 20. No exception polynomial or threshold was evaluated.
Sections 7 and 8, the Japanese proof and the registration description
now state the scope of the uniform specialization argument.

## Reproduction

Extract GST_v3.214_distribution.zip into an empty directory.
Use Python 3.12 with assertions enabled at its root. Preserve UTF-8 text and LF endings.
Keep build files, caches and the virtual environment outside that directory.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

For a byte comparison with the archive in the parent directory use

    python -B code/replay.py --full --archive ../GST_v3.214_distribution.zip

The verifier checks the inventory of 28 files, the 27 other files against
the manifest, ten transcripts and the final state of the tree. The total
computation budget is 27,500,000,000 bytes. At most four groups run in
parallel. Use GST_STREAMS=1 to run them serially. On platforms offering
RLIMIT_AS the scripts request at most 1,650,000,000 bytes of virtual
address space per process. The reference system used Debian 13 and Python 3.12.16.
The workflow targets Ubuntu 24.04. The local tests use the same Python
minor version, package pins and verification commands.

## Proof and code map

The rank interpretation (9) and the previously known first coefficients
are inputs from reference [1]. No earlier archive is required at run time.

- integral214.py computes the face integral, the derivative at virtual
  multiplicities and the closed expression (22) for 3 <= p <= 20.
- augmented214.py computes the exact ranks (58) at six parameters by
  modular pivots plus rational kernel certificates checked over the integers.
- fiber214.py checks the four positions, the six-point fiber and (27)
  by polynomial arithmetic.
- products214.py enumerates products directly over the integers, including
  some formal heights satisfying the split-mass condition of Theorem 3.
- upper214.py clears polynomial denominators in 36 exact identities.
  These finite parameter computations certify all weights in (39), using
  the proof for larger M in Section 5. They are not truncated series tests.
- cross214.py evaluates the expressions at three integers by a different
  enumeration of multiplicities. It is a separate check at 108 points.
- fields214.py verifies lower bounds from (49) to (54) modulo 65521.
  Its arrays are signed 64-bit integers. Reduction after each convolution
  bounds each sum by 441 times the square of the modulus. The initial
  factorial products are formed with unbounded Python integers.
- second214.py derives the starting polynomial from the integrated
  expansion, sharing orbit generation with integral214.py. It uses
  explicit transfer matrices and row reduction modulo 1009. The two
  finite-field checks share the same theoretical operators and truncations.
  The upper bound uses neither finite-field calculation.
- documents.py checks numbered displays, log agreement, registration data,
  links, the printed command, the two cases of the height test in
  Section 7 and the distributed PDF. These checks concern consistency
  of the texts. The argument in Section 7 is mathematical.
- tamper214.py exercises negative controls on in-memory copies.
- limit.py and replay.py implement the resource guard and the main driver.

Verification is separate from peer review, publication and hosted Actions.
The preprint and accompanying research materials follow the series license,
CC BY 4.0. https://creativecommons.org/licenses/by/4.0/

## Rebuilding the PDF

Use a separate build directory containing a copy of paper.tex. The reference
uses pdfTeX 1.40.26 (TeX Live 2025/dev on Debian 13) and URW fonts. Run the following TeX command
three times after exporting the environment.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.214_EN paper.tex

To compare a rebuild from the extracted archive root, use

    python -B code/documents.py ../build/GST_v3.214_EN.pdf

The default comparison checks extracted text, link rectangles, bookmarks
and 100/200 dpi RGB images on every page. The following optional command
also requires the original typeset PDF digest.

    python -B code/documents.py --strict ../build/GST_v3.214_EN.pdf

The reference build was repeated in two clean directories. A different
TeX installation may produce different bytes even if the comparison
above passes without --strict. Use --strict on a fresh build. During
storage the standalone PDF changed at the byte level. The archive
contains its exact readback, which is covered by SHA256SUMS.txt.
Use the distributed digest below for the standalone PDF and the copy
in the archive.

Original typeset PDF SHA-256
da7ceaf91f539e7d408658ea961b98ffa9e90006f1f684559137512ac6c70fca

Distributed PDF SHA-256
dc6b92b6dad530baef1a7149c6f0e926805df2407b7d242c163eb75ff832560a
