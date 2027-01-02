# Generative Structural Theory v3.209 — An Explicit Bound for First Differentiation at Mixed Gaps

Final distribution · Preprint · 2 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25836858  
Series repository https://github.com/Koji-Okino/GST-V3

## Reproduction

Use Python 3.12 with assertions enabled in a clean extraction. Run from
the directory containing SHA256SUMS.txt. Keep the ZIP outside the tree.
The dependency pins and replay command match the saved GST-V3 workflow.
Local checks use Python 3.12.16 on Debian 13. The saved workflow uses
Ubuntu 24.04. No hosted run is claimed.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

For a byte comparison against all 24 archive members, use

    python -B code/replay.py --full --archive ../GST_v3.209_distribution.zip

The manifest covers 23 files. The replay compares the entire inventory
before and after execution. Two workers reproduce eight transcripts in
results/. Set GST_STREAMS=1 for sequential execution. After installation
all calculations run offline. Where RLIMIT_AS exists, limit.py sets a
per-process address-space ceiling of 1,650,000,000 bytes or less.
Keep text files in UTF-8 with LF line endings.

## Scope of the results

For admissible triples with M >= 2p, the series agrees with the proposed
one through weight M+2p+3. At M = 2p the difference first appears in
weight 4p+4 and has coefficient one. For M >= p(max(H,6)-2)-1 the full series and
flatness follow. The bound leaves a finite range for fixed p,H. The
general case M > 2p remains open, as does the boundary correction for
arbitrary admissible M = 2p. The eight individual boundary calculations
do not prove that conjecture.

## Release changes

In the example on page 16 with (p,H,M,k) = (4,9,8,21), the dimension
of S is 65. The dimensions of Y, S, Z and the intersection are
109, 65, 63 and 64. The sum has dimension 110. The excess is 64 - 63 = 1
in weight 20 of Q_1. Both sources and the PDF agree with the original
grid log. The local adjunction argument on page 11 now tracks the degree
and the exponent bound at each step. The statements of the five theorems
and all 52 numbered equations are unchanged.

## Proof computations

- ranks209.py checks the two ranks of v3.208 in each of 197 admissible
  triples for 20 pairs (p,H) with M > 2p. Of these 172 are below the explicit
  threshold and 25 overlap the general proof.
  Lines give p, H, M, weight, rectangle dimension, expected rank and
  computed rank. All modular ranks use the prime 65521.
- boundary209.py builds the simultaneous quotient modulo 65521.
  Equality of its total dimension with the characteristic-zero stable
  set count certifies each weight. For each of the eight cases the log
  gives parameters and summary statistics, followed by coefficient
  vectors for the simultaneous quotient, cokernel and correction.
  Coefficients start in degree zero. The p = 3 check compares the
  numerators of the two interval formulas symbolically.

## Further checks

- gram209.py constructs the Dunkl pairing on monomials, verifies the
  triangular entries and checks the ordinary and first-order kernels.
  The final two columns pair each numerator M with a valuation at M/H.
- grid209.py checks the intersection calculation over the rationals at
  184 nonempty weights across eight profiles. The final columns record
  the deviations for the two-tail and one-tail series. Totals cover only
  the tested weights. At M = 2p the correction appears in the log for
  the shifted series xQ, one weight later than in Q.
  The last line tests the two extra weights for 921 admissible triples
  with 2 <= p <= 12, 5 <= H <= 16, 2p <= M <= 2p+12. Its entries count
  u = -1, u = 1 and all other one-row probes (including the first probe
  of a two-row test), followed by odd and even two-row tests and the
  extra check for the boundary leading term. The u = -1 count records
  the zero-rank case in (32), which requires no numerical probe.
- crossrank209.py repeats the 394 ranks modulo 32003 using full monomial
  relation matrices in each weight and direct binomial expansion for
  centering. It checks the dimensions in 6484 graded pieces, counting
  weight zero for each triple. Each line gives p, H, M, the rectangle
  top weight, dimension, beta and the two ranks at K0 and K0+1.
  The binary64 products have exact integer inputs and intermediate sums
  below 2^53, as detailed in the source. The two implementations share
  formulas (26), (43) and the FLINT finite field linear algebra backend.
- crossgrid209.py builds the unscaled coefficients by logarithmic
  differentiation and uses exact rational row reduction. It compares
  the discrepancy in (24) to (5)-(6) at 93 nonempty weights across
  four profiles. The first rechecks the corrected example. The other
  three test M < 2p through k = 22, 24 and 26 for (p,H,M) = (4,15,7),
  (5,10,9) and (6,9,11). In these cases the modular upper bound from
  boundary209.py shows vanishing in the required reflected weights.
  Each line marked 'Reflected zero range' lists p,H,M,q, the modular
  top weight and the smallest and largest reflected weights used.
  The column 'sum' gives the dimension of Y+S. These finite checks
  make no assertion of flatness for M < 2p.
- documents.py checks the two sources, numbered equations, registration
  metadata, PDF and six study logs. It regenerates the finite range of
  the rank calculations and cross-checks the reported dimensions.
  Page 16 is matched against the logs and both sources.
  tamper209.py tests failure detection on in-memory copies. These tests
  check consistency. Independent mathematical peer review is pending.

The DOI in the metadata does not imply public availability.
The paper and verification materials use CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with the packages in the preamble. The reference environment is
TeX Live 2025/dev on Debian 13. Keep the job name, epoch and font mappings
fixed. Run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.209_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.209_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the original typeset hash. Bytes can change
during storage or with another TeX engine, package or font version.

Original typeset PDF SHA-256

    b29237f5f97cde288ef5fc0186afb37d25429f25ee089622a56652e54c6bf555

Distributed PDF SHA-256

    aa0f6506556ccbce4e9dbc7fe662638dd56de69c121672def03ecbc6847e6892
