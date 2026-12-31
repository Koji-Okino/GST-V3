# Generative Structural Theory v3.142

**Split Weights and Unique Directions at Fixed Endpoints for Five Binary Forms of Degree Nine**

Preprint · Koji Okino · SD Lab LLC · 25 December 2026
DOI 10.5281/zenodo.25603195

## Read the paper

The English preprint is GST_v3.142_EN.pdf. Its source is
paper.tex. PROOF_ja.md contains the Japanese proof with the same 56 numbered
displays. ZENODO.md contains the bibliographic record.

The first problem fixes the fifth form at zero, assumes degree 18 and
permits all 15 split types. The
second uses the prescribed degrees in (20) and the scheme in (21). The 968
profiles are candidates after necessary tests. The bounds in Sections 4–6
do not assert the existence of any fiber of length three.

## Replay

Unpack into a new directory. Use Python 3.12 with the versions pinned in
requirements.txt. The test environment used CPython 3.12.16 on Linux.
Install packages in an environment outside the extracted directory.
From the directory containing this file run

~~~text
python -m pip install -r requirements.txt
python -B code/manifest.py
python -B code/replay.py --full
~~~

The replay compares each program's complete stdout with the corresponding
log under results, normalizing line endings. Checks may finish in different
orders. The default runs the eight checks below. The full option adds both
coefficient table checks. Use the supplement option alone for just these
two, or append --serial to run one check at a time. Allow several minutes.
The two interpolation programs also accept --jobs 1 when run individually.
The code uses exact arithmetic. Do not enable Python optimization. The limit
module caps the process address space at 27500000000 bytes where RLIMIT_AS
is available and leaves a lower existing limit in place.

## What is tested

- quintic142 verifies the ten relabellings, the projected multiplicities,
  the minor of size 19 and the two generators of the quintic kernel.
- even142 checks the split indicators, residual identities, interpolation
  and polynomial identities used to exclude the specified transposition.
- common142 calls projection142 to reconstruct the first homogeneous
  resultant modulo 998244353, including infinity, and to compute the
  projected multiplicities. It reconstructs the second resultant from
  K142.json with the degree correction and takes the gcd. It then calls
  boundary142 for the sixteen extension-field tests in Section 6. The
  threshold rows in the log use only the first projection, before the gcd
  or local exclusions. The last column of those rows uses reflection.
- faces142 checks all pairs of the eleven residue centers, both orders,
  the initial polynomials and their common exponents.
- edges142 computes twelve additional support bounds along 23 curves.
- exceptional142 checks seven rational lines and fourteen quadratic norm
  calculations. Conjugate orders are equal in characteristic zero.
- documents checks the shared displays, metadata, file digests, numerical
  bounds and consistency of the boundary table with the recorded log.
- pdf_check verifies the distributed PDF, recorded builds, metadata,
  hyperlinks, text, rendered pages and the extracted command.

The supplemental programs bivariate139 and alternate142 check all
105621 and 139129 coefficients of the respective residue tables. Each
entry at row i and column j is the coefficient of u^i v^j, starting at zero.
No expansion of the two integer resultants is required. Formula (56)
defines the rational equation by retaining full powers of the eligible
irreducible factors. The computation proves a degree bound for it.

The files profiles141.txt and profiles142.txt contain 978 and 968 lines.
Each digit is one weight, in the order 1, 2, 3, 4, 5, 12, 13, 14, 15,
23, 24, 25, 34, 35, 45. The second table preserves the order of the first
while excluding the ten lines with a digit 4. The latter exclusion uses
the proof in Section 2. The rank characterization in Section 3 is for
fixed labelled divisors. It does not test all positions of the nine pairs.

## Earlier results

The proofs use the four cited preprints as inputs. Optional comparison
requires their original archives named GST_v3.N_distribution.zip with
N equal to 137, 139, 140 and 141 in a sibling directory named priors.

~~~text
python -B code/priors142.py ../priors
~~~

Compare stdout with results/priors142.log. This checks the archive hashes,
the internal digests, cited passages, inherited files and the row change.
It does not reprove the cited theorems.

## Independent PDF builds

With pdfLaTeX and the packages used in paper.tex available, supply a new
path outside the extracted directory. The recorded engine was pdfTeX
1.40.26. The build helper fixes the date and runs two passes in each
of two clean directories.

~~~text
python -B code/rebuild.py ../new_build_142
python -B code/pdf_check.py ../new_build_142
~~~

The strict comparison requires the recorded TeX output digest. For a
different TeX installation the following option checks the extracted
text and the RGB pixels at 100 and 200 dpi and reports any binary difference.

~~~text
python -B code/pdf_check.py --visual ../new_build_142
~~~

The distributed PDF includes storage metadata. Its hash and the raw TeX
hash are separate entries in results/pdf_check.json. The archive contains
the same PDF as the separately distributed file. To include the original
ZIP in the manifest check, pass its path as the one argument to manifest.py.
