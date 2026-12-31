# Generative Structural Theory v3.172 — A Parity Obstruction in Degree 32, Multiple Covers and Recovery of Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25707341

The English preprint GST_v3.172_EN.pdf has 40 pages, six sections, five theorems and 62 numbered displays. The TeX source is paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit fields and four direct references.

## Results and limits

- Section 1, pp. 2–5. For the prescribed degree 32 data the parity argument excludes graph III, including repeated split roots. The input list of real candidates is inherited.
- Section 2, pp. 6–16. Two interpolation determinants leave dimension at most five near each realization in a normalized chart. Five bases suffice for the rank one tests. The new upper bound for I and IV together is 72,571,589,668,566. The previous comparison value is the optimized bound in v3.171 Theorem 4, namely 3,364,911,391,995,496,947. Existence remains open.
- Section 3, pp. 17–19. For real rank four, g at least two and n greater than 4g, infinitely many classes occur precisely when an admissible lower degree example exists. At gap four in degree 64 this is equivalent to existence at gap two in degree 32.
- Section 4, pp. 20–26. The completed ring formula uses fixed split multiplicities with three distinct marks fixed, g < A, b > 0 and the local alternatives in (34). Higher critical orders outside type A are untreated.
- Section 5, pp. 27–38. In the 196 inherited profiles the maximum bound drops from twelve to eleven. It is four with at least eight heavy splits. There are 639 improvements and 1,135 conditional uniqueness results. A bound is no assertion of existence or sharpness.
- Section 6, pp. 39–40. Open questions and references.

## Data and conventions

The three files in data/ are exact copies from GST_v3.171_distribution.zip, SHA-256 9c3f25ee73b125f606dab70e422d63d5b61bcc36d0c29430a39588e33252ee12. The two TSV files came from its results/ directory. The fourteen profiles came from data/minimum163.txt. The scripts take the earlier theorems and the inherited classifications as inputs.

Keep leading zeros. Profiles use the five singleton labels followed by 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Observed sets are unordered, serialized in lexicographic string order as in v3.171. The table results/five172.tsv gives the old and new bounds, one row per choice. The script derives the unlabelled counts separately using all 120 permutations.

In results/rank172.tsv, the pair of columns graph and source_positive identifies the inherited orbit. The column positive gives the vector used in (29). The three digits of frame list the labels whose positive slots are sent to zero, one and infinity. The table below lists every simultaneous sign reversal relative to the positive column of data/local171.tsv. The remaining six rows keep that column unchanged. Reversal sends each digit z to 2 minus z and preserves mixed labels.

| Graph | source_positive | positive in local171.tsv | positive in rank172.tsv |
| --- | --- | --- | --- |
| I | 01112 | 01121 | 21101 |
| I | 11112 | 11121 | 11101 |
| I | 21111 | 21111 | 01111 |
| IV | 11112 | 11112 | 11110 |
| IV | 11121 | 11121 | 11101 |

The cost columns describe the degree estimates in Section 2. The columns s and t give the two adjacent pairs. In each of these rows r = 1. The two determinant degrees are bounded by d0 and d1, respectively. M0 is the initial cost in (27). Each entry of exchange replaces just the corresponding entry of basis, starting afresh from the initial basis. M is the maximum over the five bases. The contribution is d0 times d1 times M to the fifth power. The script minimizes over the indicated choices, with tuple order resolving ties. These are upper bounds from one construction.

## Reproduction

Use a clean extraction, a trusted Python environment and active assertions. The tested versions are Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6. Python 3.10 or later is required by the scripts. Run from the extraction root.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.172_distribution.zip
~~~

The first command checks the complete manifest then executes six checks against results/*.log. The second also compares every archive member with the extracted file and requires the archive at the stated path. Keep additional files and builds outside the extraction. Newline translation of script output is normalized. The input files and stored tables are compared as bytes. The calculation scripts apply an address space ceiling of 27,500,000,000 bytes on systems supporting RLIMIT_AS. Use an external limit where this interface is absent.

| Script in code/ | Scope |
| --- | --- |
| parity172.py | Exponents in (5) and (10), signed counts and the final contradiction. |
| cut172.py | Exact modular witnesses in (16)–(19), including all 150,570 determinants. |
| rank172.py | Sign test and orbit coverage for all 17 input charts, all five sign reversals, bases, exchanges, frames and the eleven rows of (29). |
| triple172.py | Incidences, 5,166 new bounds, the split of 197 rows into 93, 46 and 58, and unknown assignments. |
| identities172.py | Duality, nonzero slopes in the projected tensor bases, degree identities, contact bracket, binomial examples and recurrence, and the symbolic resultant. |
| documents.py | Inherited fingerprints, bilingual displays, bibliography, numerical summaries and PDF structure. |

The modular witnesses establish nonvanishing at the specified points. The argument about symmetric products in the paper is needed to deduce the dimension bound. The formal deformation proof is mathematical. The proof after (44) treats every positive integer s. The script also compares the initial value and the two successive ratios symbolically and tests the first 32 cases.

## Rebuilding the PDF

Use two clean directories outside this tree. Copy paper.tex to each, set SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC, and run the following command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.172_EN paper.tex
~~~

For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching fonts and packages. The strict check compares bytes before the addition of provenance metadata. A different toolchain can produce the same text and pixels with a different SHA-256. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.172_EN.pdf ../B/GST_v3.172_EN.pdf
~~~

Every supplied build is compared against the distributed PDF by extracted text and RGB pixels at 100 and 200 dpi on all 40 pages. The strict option also requires the original binary hash before provenance metadata was added. Omit that option to compare extraction and rendering in a different installation. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | 15af1209eeff6f3c4097561d9bbe6b2468a68682fa99826ad7a28d01fc7c9c8c |
| Distributed PDF with C2PA metadata | 6829d1160cec617a45371b02d57110e3939e446f7b895838f27db7e93f1514ab |
