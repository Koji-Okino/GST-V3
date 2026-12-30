# Generative Structural Theory v3.191 — Finite Tests for Laurent Coefficient Dependence, Mixed Multipliers and Residual Stars

Final distribution · Preprint · 2026-12-31 · DOI 10.5281/zenodo.25777993  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## Scope

For each fixed index the paper reduces the dependence conjecture to a finite test. It does not establish the conjecture for all indices. The mixed search for index six still contains 23,928,886 triples after the specified filters. The 51 residual-degree-eight candidates in [1] remain candidates. The reconstruction test assumes fixed map and factor data.

The archive contains 38 files. The English PDF has 27 pages. Its source is paper.tex. The Japanese proof in PROOF_ja.md has 597 lines. ZENODO.md contains the registration metadata. The numbered references [1]–[4] are listed there. Use the corrected distribution for [3]. SHA256SUMS.txt covers the other 37 files. Use the separately supplied archive digest to check the download.

## Proof and verification notes

- Page 12 gives the leading term in the free translation variable and explains why the constant coefficient is regular. Page 13 treats the pure case j = 0 by the node isomorphism in [2, pp. 6–7]. For j > 0 it uses the kernel decomposition before [2, (20)] and the recurrence [2, (9)]. The two arguments are also given in Section 3 of PROOF_ja.md.
- On page 15 the vanishing after setting all u nodes to zero uses [2, (19)]. The two possible retained groups come from [2, (22)] and the paragraph following it. The weighted assignment bound uses [2, (23)–(27)]. The initial count of 6,501 included the total row in box191.log. The 6,500 data rows count 23,928,886 triples. These are search bounds only.
- Pages 9 and 11 detail the direction of continuation and the degree cost of the exact terms. Pages 14 and 25 state the common-divisor cases and the realization hypothesis. The conclusions of the paper and all 41 displayed formulas are unchanged from the second research draft.
- The 13 checks cover the centered and shifted recurrences, direct rational computations, counts and distribution integrity. The exploratory algebraic bound for a future version is outside this distribution.

The series repository is https://github.com/Koji-Okino/GST-V3. Keep the original filenames, directory layout and LF line endings when copying this release. The ZIP belongs outside the extracted directory.

## Reproduction

Use a clean extraction in a trusted environment. The working directory must contain code, data and results. Do not use Python optimization or place extra files inside the extraction. We recommend Python 3.11 or later, a C++17 compiler and the packages in the command below. The tested environment used Python 3.12.16 and GNU g++ 14.2.0 on Linux. No OpenMP or network connection is needed for replay. An executable temporary directory is required. Set CXX to the compiler executable if needed.

~~~sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 PyMuPDF==1.26.6
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.191_distribution.zip
~~~

The two replay commands are alternatives. The second also compares all extracted files with the original ZIP. The program verifies the inventory before running 13 checks, comparing their output with the corresponding logs. On systems supporting RLIMIT_AS, limit.py sets at most 1,500,000,000 bytes per process, including compiler children by inheritance. Replay uses at most three simultaneous checks. Keep the overall job within 27,500,000,000 bytes. On other systems enforce the ceiling externally. Compilation uses -O3 -std=c++17 without NDEBUG. The centered sweep is the longest step.

## Checking a specific result

Run a single script using python -B code/NAME.py. The logs use spaces except for the tab-separated source table. Both modular rank scripts require their assertions to remain enabled.

| Script | What it checks |
|---|---|
| check_pure191 | The 62 terminal cases, in two enumeration orders. Falling factorials and logarithmic differentiation give the two modular rank computations. Columns in the log give the dimensions of A, the column count of B and the two ranks. |
| motion191 | Six rational examples of the word span modulo total derivatives, the gcd test and the velocity identity. These illustrate the algebraic part of Section 3. The independence of periods is proved in the text. |
| sweep191 | Compiles sweep.cpp twice and checks all 1,589 mixed triples. The two primes share the recurrence and implementation. Column order in the log is e m q i j r last_index rows columns rank. |
| shifted191 | Uses the dimensions and case labels in sweep191.log. It constructs the partitions afresh, applies the shifted recurrence [1, (5)] modulo 65519 and expands the centered products by [1, (3)]. Gaussian elimination with row exchanges verifies all 1,589 ranks. The underlying duality is shared with the centered runs. |
| cross191 | Finds the gaps by congruences. For the 79 cases of weight at most 28 it clears denominators in the original coefficient space and computes the rank over the rationals. It also compares all 6,500 rows and the maxima by inclusion-exclusion. |
| example191 | Checks (7,10,29) in weight 35 directly over the rationals and by the shifted recurrence. |
| box191 | Counts the remaining search by (i,j). The maxima need not occur together. Counts use binary search in lists of coprime integers. The range of m is a half-open interval in the code. |
| layers191 | Implements the layer algorithm over the rationals for eight examples. The first four lists are from kernel190.log in [1]. |
| direct191 | Computes the other four lists by the full kernel in each weight. The output is compared with layers191 in documents. |
| mixed191 | Symbolically checks four rational identities in the two boundary arguments. |
| star191 | Checks the polarizations, local signs and reflections, a rational rank-eight example and all 51 rows of data/boundary190.tsv from [1]. |
| documents | Checks the metadata, displayed formulas, logs, table and PDF. |
| tamper191 | Tests single-file changes, removals, additions and mutations of each displayed formula in memory. |

The minimum-weight multiplier result is [4, Theorem 1]. The sixth-coefficient argument also uses [4, Theorem 4]. For a direct audit of the new analytic step see pages 7–11. The finite-field argument uses only rank lower bounds, combined with the exact kernel inclusion in Section 2. Full column rank in Section 3 requires only one good prime.

## Arithmetic limits and verification

Both C++ programs check primality by trial division. Their recurrence denominators range from 1 through 80, and pivots are inverted only after testing the reduced entry for zero. The centered computation uses inverse tables and the shifted one uses modular powers. All part indices fit in a positive byte. The centered recurrence is bounded by 2,300,000 times 65,536 squared before reduction. Elimination has at most 56 columns. Even 57 times 65,536 cubed fits in a signed 64-bit integer. The shifted computation reduces before multiplication by a reciprocal. Its conversion sums have at most 41 terms with individual absolute values at most 65,518 squared. The shifted recurrence has at most 80 split terms and 40 joins, with N below 3,200. Binomial coefficients are reduced in Pascal's triangle.

The final 79 rows of results/cross191.log use LF endings and columns e, m, q, final index, ambient dimension, rank before and rank after. To reproduce the rank-eight obstruction alone, run python -B code/star191.py. The two double fibers are at zero and infinity. Two nonsplit matchings can occur for these unrealizable data.

## Rebuilding the English paper

Use a separate build directory. On a system with pdfLaTeX, the fonts and packages listed in the preamble, run these commands from the root of the clean extraction.

~~~sh
build=$(mktemp -d)
cp paper.tex "$build/"
(
  cd "$build"
  export TZ=UTC SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
  for pass in 1 2 3; do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.191_EN paper.tex || exit 1
  done
)
python -B code/documents.py "$build/GST_v3.191_EN.pdf"
~~~

The last command compares text, external links and rendered RGB at 100 and 200 dpi. For a byte comparison with the original build, add --strict to documents.py with a build path. This optional mode depends on the precise TeX installation, fonts and package versions. The original used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). A different engine or package build may give a different byte digest. The distributed PDF was read back after storage, which added file-level metadata. It is identical to the standalone distribution.

- Original build SHA-256 is d21e59578ffeeb0347b601c7e8ad3c7519b03e10d6f7484727cb2c261ed545cb
- Distributed PDF SHA-256 is 2bc041b5a86bb51a33494ecb52b2cd2e509c7367928fb9a221f31267cabf3f82

