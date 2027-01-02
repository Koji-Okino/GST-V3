# Generative Structural Theory v3.211 — Length Ranks in Every Weight and Nonnegative Corrections at Mixed Gaps

Final distribution · Preprint · 2 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25859608  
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

For a byte comparison against all 22 archive members, use

    python -B code/replay.py --full --archive ../GST_v3.211_distribution.zip

The manifest covers 21 files. The replay compares the entire inventory
before and after execution. Two workers reproduce seven transcripts in
results/. Set GST_STREAMS=1 for sequential execution. After installation
all calculations run offline. Where RLIMIT_AS exists, limit.py sets a
per-process address-space ceiling of 1,650,000,000 bytes or less.
This limit applies to each process. The project budget for the computation
is 27,500,000,000 bytes. A sampled sum of resident sizes across the process
tree describes one run and may miss peaks between samples.
Keep text files in UTF-8 with LF line endings.

## What is proved

Theorem 1 proves coefficientwise nonnegativity, monotonicity in p,
a decreasing tail in each parity and equivalence to flatness for
admissible M > 2p. Theorem 2 proves equality through 2M+3+(M mod 2)
and the sufficient threshold (38). Theorem 3 concerns rows at H >= 5
and 2s < M in every weight. Row weight k corresponds to w = k-1.
The prediction at every M > 2p and the full boundary correction are
still open. The bound need not be optimal.

## Changes from the first draft

The statements of Theorems 1-3 and the bounds are unchanged. Section 3
specifies which coordinates move under continuation. Section 4 derives
the parity step from the joint injection in [2, (10)]. Section 5 states
the full scope of the count (28). Section 6 gives a direct proof of the
unrestricted count in (24) and adds the full exchange vector and its
leading part to (43). Section 7 specifies how parallel lines are counted.
The numbers of the equations and the printed page locations are stable.

## Proof computations

- minors211.py constructs (33)-(36) over Z[N,y] with N=s and y=M/H.
  The 12 rows of minors211.log give t, lower height, u, size, constant
  and all nonconstant factors. Use (33) for the exact height ranges.
  Both determinant methods use the same polynomial matrix and FLINT.
  The first uses fraction-free elimination with exact remainders,
  the second expands by rows over subsets of columns. Each factored
  result is multiplied back and its factors tested for nonvanishing.
- grid211.py computes (42) directly using (41) and integer matrix ranks.
  The lines after "Case" record all layers, intersections and actual
  gains. The example concerns the loss in adding ranks separately.
  No general assertion beyond (38) is based on this sample.

## Supplementary tests

- direct211.py expands every binary subset over the rationals. It
  compares the seven columns, including unused ones, with the evaluated
  polynomials from minors211.py. In each profile M=2N+u-t-1. Here the
  letter D contributes one extra part to the unsplit length.
- nodes211.py checks interpolation on 216 grids and compares continued
  evaluations with direct signed sums for 108 layers. The 381 words
  having both high blocks and double threes test their interaction.
  The 624 removed lines count the initial b = X+Y lines across grids,
  excluding the later vertical lines. For n = 0,...,8 the subtotals are
  4, 18, 31, 46, 63, 82, 103, 126, 151. The code verifies both gaps
  separately against the closed counts in Section 7.
- bounds211.py enumerates restricted partitions and uses a second
  calculation with Gaussian polynomials. It checks the signed product
  for S, the counts in (30)-(31), the upper bounds on ranks and the
  first obstruction (39). Counts alone do not prove rank attainment.
- The main grid211.py sample uses 35 admissible triples with M > 2p.
  It checks 426 nonempty layers with 2s < M and 248 intersections.
  The last nine records, labelled Below, check (43) for the triples
  of v3.210, equation (46). They are separate from these totals.
  Across the nine examples the original matrices have 852 rows and
  2113 columns in total. The program constructs 67 Euler relations and
  nine exchange vectors with 357 nonzero exchange coefficients. In
  each example it tests the leading terms, the zero matrix product
  and equality of relation rank and nullity. The integer row scales in
  (41) are compensated by inverse scales on relation coordinates.
- documents.py checks numbered equations, sources, registration text,
  tables, test words, the PDF and the study transcripts. tamper211.py
  exercises negative controls on in-memory copies.
- Samples are finite consistency tests. Separate algorithms in the
  package share mathematical inputs. No external review is claimed.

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
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.211_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.211_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the original typeset hash. Bytes can change
during storage or with another TeX engine, package or font version.
For example, adding --strict is appropriate when reproducing the
reference environment. The default comparison still checks every page
and the distributed digest. An exact rebuild check can be run with

    python -B code/documents.py --strict ../build/GST_v3.211_EN.pdf

Original typeset PDF SHA-256

    25cc5f9c3b110a1872201e5de1df98d1b4f032ec44e844289a2b578e2dd1cccd

Distributed PDF SHA-256

    51df00c7ad080d26e7d4a5dc4b14d8a2ffa116139c5fa1a9a24075c8f15e8e6a
