# Generative Structural Theory v3.210 — Length Filtrations and Sign Changes at Mixed Gaps

Final distribution · Preprint · 2 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25836879  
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

For a byte comparison against all 26 archive members, use

    python -B code/replay.py --full --archive ../GST_v3.210_distribution.zip

The manifest covers 25 files. The replay compares the entire inventory
before and after execution. Two workers reproduce nine transcripts in
results/. Set GST_STREAMS=1 for sequential execution. After installation
all calculations run offline. Where RLIMIT_AS exists, limit.py sets a
per-process address-space ceiling of 1,650,000,000 bytes or less.
Keep text files in UTF-8 with LF line endings.

## Scope and notation

For admissibility see (1) of paper.tex. Use k = w+1 when passing from a
coefficient in weight w of D = Q_1 - D_p to the row calculation at k.
In the logs Q-D denotes the signed discrepancy and dimQ denotes Q_1(1).
For M > 2p, Theorem 1 gives two sufficient bounds. For M <= 2p, Theorem 2
determines coefficients through weight 4p+6 and gives a sign change for
M < 2p. Neither the full prediction for every admissible M > 2p nor the
full correction conjectured at equality is proved here.

## Proof details

Section 4 uses the free vector space on the omitted multipliers. On page 15
the three product relations for k-2M=5 have a triangular minor with
determinant N((c)_N/N!)^3. Page 16 separates the overlap at H=6 by a
column of length N+1. Pages 26-27 derive the coefficient recurrence,
construct inverse maps for the quotient and justify early elimination.

## Proof computations

- layers210.py uses fraction-free determinants and factorization over
  Z[N,y,T]. Here T denotes T_0 in Section 5. Each record gives r, the
  height class (7 includes all H >= 7), h, size, constant and factors.
  The first two rows of (34) each split into two height classes.
  Two of the 13 formal checks correspond to impossible parities at H=6.
- series210.py checks the eight representative rows of (45) by counting
  partitions. It compares 51,872 coefficients of W-A-xD_p to the counts
  for 890 triples and 284 coefficients to the nine full series. It also
  checks the observed degree (49) for those nine triples only.
- small210.py computes the simultaneous quotient modulo 65521 using
  the differential presentation of Section 7. The sum of dimension
  bounds in each example attains the characteristic-zero lower bound
  from normalized stable sets. Every summary is followed by the three
  full lists C, Q and Q-D starting at weight zero. The summary reports
  first and last negative weights, first positive weight and its value.
  The last line counts a shorter test ending at k = 4p+3.

## Further checks

- plane210.py computes rational ranks after clearing denominators in
  396 slice configurations. It includes redundant samples with more
  fixed parts than the layer length. The proof does not rely on them.
  The last 23 checks use the original integer grid and exact rational
  ranks of Y, S, Z and Y+S. Five lie beyond the two-weight extension,
  ten cover the two additional weights and eight treat M <= 2p.
  The corrected v3.209 example at (4,9,8,21) again has dim S = 65.
- direct210.py enumerates all split subsets over the rationals without
  using conditional means for the evaluated sums. The profile lists
  and the normalized polynomials come from layers210.py. The column s
  denotes the number a of extra fixed twos. Modes grid and minor cover
  the two formal H=6 cases using a separate weight and an H=7 copy.
- other210.py repeats the nine calculations modulo 32003 in reversed
  variable order using the same quotient routine. It recovers series
  by partition enumeration and counts upper sets of gaps separately.
- binomial210.py checks all 413 entries of the nine C series modulo 1009.
  It expands the two powers by multinomial coefficients and reduces
  monomials by previously obtained leading terms. All rows are derived
  relations, so the remaining counts bound each dimension from above.
  The bound on the total is sharp in each of the nine examples. This
  implementation uses neither the differential elimination nor the
  multiplication tables in small210.py. It shares NumPy, python-flint
  and the lower bound from stable sets. The log lists the number of
  leading terms, overlap differences and original coefficient rows.
- documents.py compares the English and Japanese equations, the nine
  table rows, the registration, the PDF and the seven study transcripts.
  tamper210.py checks failure detection in memory. These consistency
  tests do not constitute independent peer review.

The DOI in the metadata does not imply public availability.
The paper and verification materials use CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with the packages in the preamble. The reference environment is
TeX Live 2025/dev on Debian 13. Keep the job name, epoch and font mappings
fixed. Run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.210_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.210_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the original typeset hash. Bytes can change
during storage or with another TeX engine, package or font version.
For example, adding --strict is appropriate when reproducing the
reference environment. The default comparison still checks every page
and the distributed digest. An exact rebuild check can be run with

    python -B code/documents.py --strict ../build/GST_v3.210_EN.pdf

Original typeset PDF SHA-256

    b7b84389608868fe3e26140b1f9fda4a220eafa39d93c96e355a5131737254fd

Distributed PDF SHA-256

    4470cb2d60a9e7deba4f9c3894c837a03f0166ae77750afa089b042953e3f95b
