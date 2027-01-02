# Generative Structural Theory v3.212 — Critical Length Ranks and Recovery across Lengths at Mixed Gaps

Final distribution · Preprint · 2 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25859622  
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

    python -B code/replay.py --full --archive ../GST_v3.212_distribution.zip

The manifest covers 23 files. The replay compares the entire inventory
before and after execution. Two workers reproduce eight transcripts in
results/. Set GST_STREAMS=1 for sequential execution. After installation
all calculations run offline. Where RLIMIT_AS exists, limit.py sets a
per-process address-space ceiling of 1,650,000,000 bytes or less.
This limit applies to each process. The project budget for the computation
is 27,500,000,000 bytes. A sampled sum of resident sizes across the process
tree describes one run and may miss peaks between samples.
Keep text files in UTF-8 with LF line endings.

## Results and limits

Theorem 1 treats the critical length 2n=M, n>=3 and H>=5 coprime
to M. The argument of Section 2 does not use sampled ranks. It extends
nonnegativity to admissible M=2p. Section 3 tracks a class through
successive quotients. Section 4 gives a joint test with several poles.
At even M>2p and k=2M+5 the new class at length M/2 disappears
one step later if H>=7. At H=5 no extra class occurs.

Theorem 2 proves the prediction for M>2p through weight 2M+7+(M mod 2).
It proves the full series and flatness under the bound in (7).
Theorem 3 gives all coefficients through 4p+9 for M<=2p and the first
positive coefficient at deficit two. General equality for M>2p and the
full formula at M=2p remain open. The stated bounds are sufficient.

## Changes from the first draft

All three theorem statements have the same mathematical scope. The 46
numbered formulas, their locations, the DOI and the registration text
are unchanged. Section 3 adds the direct height-four argument for the
quotient. Section 4 specifies the interpolation degree, derives the
pattern weights in (31) and gives the cancellation and index inequalities
in (32). Section 6 handles height four explicitly, separates the choice
in (39) from the condition for fitting blocks and gives the six integer
values in (42). The additional modular checks cover all 26 divisor cases.

The replay adds a polynomial identity test. The direct grid checks now
include height four and the last three branches in (46). The original
rank targets, chosen minors and their factor lists are unchanged.

## Proof computations

The scripts are inputs as well as executable verifiers. Every parameter
range is in the source. All transcripts are plain UTF-8 text.

- mixed212.py builds the two matrices in Section 5. It uses fraction-free
  elimination, recomposes the factors and checks the determinants by
  characteristic polynomials over integer interpolation grids. A third
  determinant is the specialized height-seven witness. In the logs y=c.
- bands212.py implements Sections 4, 6 and 7. A column is indexed by the
  extra length j and the sorted parts other than twos. A test is indexed
  by fixed threes, fixed twos, pairs of threes, sorted excesses of larger
  parts above four and fixed fours. Parts are enumerated in increasing
  order recursively. See scols and prof for loop order. Indices in the
  log start at zero. Each Band header lists delta, parity, the least
  stable height, column count, test count and target rank. The strict
  case records delta, parity, N, H and rank. A star marks a free variable
  in the stable range. The word mod denotes a fixed-parameter rank over
  the prime field of order 10009. Lower records u, height (capped at
  u+4), N and the full row count. An unbounded N uses the sentinel 999
  only for enumerating bounded lists. It stays symbolic in the minors.
  The integer content and every polynomial factor are recorded. The
  point selection for a symbolic minor is not used to infer nonvanishing.
  All 77 symbolic minors pass the separate exact factor and root tests.
  The six lines headed "Divisibility (42)" give the signed values and
  all pairs (M, prime) used to exclude rational roots. Each prime
  preserves the degree and the reduced polynomial has no root in its
  prime field. The code also verifies the stabilized coefficient
  identities in Section 7.

## Supplementary checks

- reflect212.py tests the height-seven interpolation modulo 1000003
  and checks scalar identities over the rationals. It does not replace
  the height induction, the case H=5 or the proof for arbitrary weights.
- direct212.py sums labelled subsets using rational monomial
  coefficients. It shares the proposed test words with mixed212.py.
- poles212.py compares the direct alternating sum in (27) with the
  continued expression from (28), (31) and (32). Both sides are
  cleared in Z[c] for 4,524 entries over 168 settings with N from 1 to 4.
  The counts for j>N and L=N include only nonzero entries. Formal test
  weights are used to exercise the formula without imposing a gap.
- grid212.py constructs the original integer-scaled rows by polynomial
  multiplication and computes exact ranks. The first totals describe
  the 21 grids at k=2M+5. The final two tables check 200 layers for
  H=4 and the coefficients 2, 4 and 3 at the last three representatives
  in (46) from the ranks of S, Y_p and their sum. No continued tests
  are used.
- bands212.py also compares against direct signed subsets at H=13,
  N=4 and M=6,7,8. These share the same lists. Two additional integer
  evaluations per symbolic minor check the determinant calculation.
- documents.py checks the PDF, both sources, the numbered equations,
  metadata and six research transcripts. tamper212.py runs negative
  controls. The manifest detects changes relative to the distributed
  list. It is not a digital signature.

The English paper and PROOF_ja.md have the same numbered equations.
This preprint has not undergone independent peer review.

## Publication and license

The DOI in the metadata does not imply public availability.
The paper and verification materials use CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

## PDF comparison

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with the packages in the preamble. The reference environment is
TeX Live 2025/dev on Debian 13. Keep the job name, epoch and font mappings
fixed. Run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.212_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.212_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the original typeset hash. Bytes can change
during storage or with another TeX engine, package or font version.
For example, adding --strict is appropriate when reproducing the
reference environment. The default comparison still checks every page
and the distributed digest. An exact rebuild check can be run with

    python -B code/documents.py --strict ../build/GST_v3.212_EN.pdf

Storage changed the byte representation of the PDF. The distributed
file is the saved standalone PDF retrieved after storage. The two
hashes below refer to the build and the distributed copy respectively.
Both copies agree in the comparisons specified above.

Original typeset PDF SHA-256

    e795127fbaa3abe171d64e832f6fd9c2ffce5f0a38b023a29894525af6fa8c5b

Distributed PDF SHA-256

    b5dd62cd823d9c2fc0be5fe4a2420ffb94ba6762d3bd985c631d0613f5344abc
