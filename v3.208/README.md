# Generative Structural Theory v3.208 — First Differentiation at Mixed Gaps: A Generic Formula and Two Rank Tests

Final distribution · Preprint · 2 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25836817  
Series repository https://github.com/Koji-Okino/GST-V3

## Reproduction

Use Python 3.12 with assertions enabled in a clean extraction. Run from
the directory containing SHA256SUMS.txt. The dependency pins and replay
command match the saved GST-V3 workflow. Local checks use Python 3.12.16
on Debian 13. The hosted runner is Ubuntu 24.04. No hosted run is claimed.

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

For a byte comparison of all 30 members, keep the ZIP outside the tree.

    python -B code/replay.py --full --archive ../GST_v3.208_distribution.zip

The manifest covers 29 files. Two workers reproduce ten transcripts
under results/. GST_STREAMS=1 selects sequential execution. The replay
checks the entire inventory before and after the run. No network access
is needed after installation. Where RLIMIT_AS exists, limit.py sets a
per-process address-space ceiling of 1,650,000,000 bytes or less.
Text files are UTF-8 with LF line endings. Keep the distribution unchanged.

## Mathematical content

Theorem 3 provides a finite test at each fixed p,H. For M > 2p,
only admissible integer roots of M^d V(H/M) require further tests.
A zero of one selected minor does not establish failure of the formula.
Theorem 4 bounds every coefficient, including in the arithmetic boundary
region. The exact result at H=4 holds for every admissible p,M.
Theorem 5 treats five additional pairs. The formula for all M>2p
remains open. The text and the parallel proof use the same 50 numbered
displays. The paper alone is also provided as the standalone PDF.

## Required calculations for Theorem 5

- cubic208.py covers (3,7),(3,8). higher208.py covers (4,5),(4,6),(5,5).
  They use the same determinants.py engine. Each pair requires two
  polynomial ranks, with no bound on admissible M. Section 6 describes
  the elimination, interpolation and integer specialization.
- Run either entry point directly with python -B code/cubic208.py
  or python -B code/higher208.py. Both regenerate every input from
  the parameters. No preselected minors are trusted.
- The header fields bound, content, factors, residual give the original
  degree bound, the degree removed by column gcds and row contents, the
  degree from nullities and the remaining bound. degree and reversed
  are d and d' of (46). shift and small give B and s. Row and column
  indices start at zero. The sha256 field covers all coefficients
  of R*(X+B) in ascending order, decimal with minus signs for negative
  integers, comma separators and no newline. The actual sign and
  nonvanishing checks use integer values, independently of the digest.

## Denominator range and validation of Table (46)

The product in (45) uses every coprime pair 1 <= s <= H, 1 <= b <= 2p.
The first draft printed an upper limit of six. The computation already
used 2p. The ten rows of (46) and all shifted coefficient hashes are
unchanged. The final transcripts append eight fields to each original row.

- cap gives 2p. nu gives the nullity modulo the cube of the parameter.
  nonzero lists the positive rational-point nullities as s/b=value.
  Unlisted coprime points in the indicated range have nullity zero.
- m6 gives the residual bound at b <= 6. delta is the sum of the
  nullities for b > 6. It equals m6 minus residual. For p = 3 the
  cutoffs agree. The remaining six differences sum to 136. The program
  interpolates both quotients for p = 4,5 using the same reduced
  matrix and compares the restored polynomials over the integers.
- evaluations counts direct evaluations of the unreduced matrix
  modulo 1000000007. For a column degree bound D, direct208.py uses
  D+1 consecutive points starting at 12 and Lagrange interpolation.
  The coefficients field counts entries up to the actual degree.
  mod_sha256 covers these residues from low to high, as nonnegative
  decimal integers separated by commas with no trailing newline.
  This check shares the projected matrices. It bypasses factor
  extraction and the forward differences used in the exact proof.
- small208.py uses products208.py to check both ranks directly for
  the 77 admissible triples with M below the indicated shift. All
  154 output rows list p, H, M, weight, required rank and actual rank.
  Ten rows overlap the 50-row products208.py sample.

The finite-field checks supplement the integer proof. Neither relies
on the shifted coefficient sign test. Only results listed in this
distribution are replayed. No external working files are needed.

## Supplementary calculations

- generic208.py implements the proof at a=0 in the full monomial
  presentation of Section 4. For p=2,3 and H=4,5 it selects at zero
  both the relation rows and a square column set after adjoining all
  modified products. It interpolates at consecutive integers from zero
  through a row degree bound and checks the determinant at -1. The
  records contain the primitive coefficients with positive constant in
  ascending order, the zero-based indices and any admissible exceptions.
- cut208.py checks Lemma 1 and Theorem 1 on small examples by integer
  row operations computing ranks over the rationals.
- products208.py evaluates both lists via rectangle multiplication
  matrices modulo 65521. For each 2 <= p <= 9, 4 <= H <= 10 with
  binom(H+p-1,p) <= 225 it chooses the first admissible M>2p.
- finite208.py checks the full two-tail presentation for p=3, H=7,8,
  M <= 31. The records give M,H,q, the dimension of B, the length
  and ranks starting at weight zero. All modular divisions use units.
  Dot products have at most 512 terms below 65521 squared. During
  elimination at most 512 such products accumulate before reduction.
  The coefficient recurrence has at most four times H+1 such terms.
  These bounds fit signed 64-bit integers.
- series208.py checks the bivariate numerator identity and a grid
  2 <= p <= 20, 4 <= H <= 20. Its W function returns (1-x) times
  the one-tail kernel series.
- documents.py compares the numbered displays, three tables, metadata,
  PDF contents and transcripts. tamper208.py tests negative controls
  in memory. The equations, metadata and transcripts also have internal
  digests. These controls test consistency and do not prove theorems.

Independent peer review is pending. The assigned DOI in the metadata
does not imply that a record is public.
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

    export SOURCE_DATE_EPOCH=1798848000 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.208_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.208_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the raw typeset hash. Exact bytes may change
with the TeX engine, packages or fonts. The default comparison requires
all content checks to pass even when a local PDF differs at byte level.
For byte-level reproduction, keep the job name, epoch and environment
above, and use --strict only with a fresh build. The distributed file was
read back after storage and differs at the byte level. It agrees with the
reference build in all content checks. Both SHA-256 digests follow.

Typeset PDF

    47554e6b62b3574b2cfca94045890273cb5f660dbda762b327595d204f7cbdc8

Distributed PDF

    d4be3df6b05ef0598be3d138285777d61ed8589a3c9d56736a9cac5ffdb29091
