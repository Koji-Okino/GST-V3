# Generative Structural Theory v3.193 — Cubic Bounds for Laurent Coefficients, Sharp Descent and Residual Stars

Final distribution · Preprint · 2026-12-31 · DOI 10.5281/zenodo.25778068  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## Scope

For an index h below e put n = h − 1. A block construction with falling factorial weights gives a conductor of weight i(j+1)(j+2)+2j for mixed gaps when m exceeds that weight. With the determinant argument of [1] this gives a sufficient cubic bound on m. At h = 6 the bound is 223. The independent threshold e ≥ 35 is for coprime mixed gaps. The rate of decrease of the minimum under proper semigroup enlargement is sharp, with equality examples for every choice of its two positive integer factors. It also gives a sufficient test for terminality.

At index six the criterion holds if q ≤ 40 or k ≤ 8. In the coprime case it also holds for r ≤ 97. The remaining 37,130 triples form a sufficient decision set for that index. They are neither a count of counterexamples nor all triples without a direct test. The unrestricted criterion, the optimal upper bounds, exceptional ranks outside the arithmetic tests, and the realization of the six entire profiles are open.

The archive contains 55 files, including SHA256SUMS.txt for the other 54. The English PDF has 30 pages. The source is paper.tex and the Japanese proof is PROOF_ja.md (740 lines). Reference numbers follow ZENODO.md. The five cited GST papers are prior results. The series repository is https://github.com/Koji-Okino/GST-V3. No archived source is required from outside this package for the replay.

## Final revision

The five theorems, three propositions, 48 numbered displays, one unnumbered display and three data tables are unchanged. The proof now explains how to insert products in the block sum, how to separate the auxiliary factor in (15), where integrality enters the descent estimate, and why swapping endpoint masses preserves the rank test. It also supplies details on the two highest transformed terms, the count of factors of two, and the homogeneous expression at the two marked points. Page 22 distinguishes the polynomial samples from the odd sizes used for the valuation test. Page 30 distinguishes the proof prime from the two supplementary primes.

Four new checks use different computational methods. Their inputs and mathematical assumptions overlap with those of the earlier checks. The replay also verifies the three TSV headers even if a manifest is regenerated, and checks that the least remaining k is 9, attained exactly 22 times with i = j = 2.

## Reproduction

Use a clean extraction. Preserve the filenames, subdirectories and LF endings. Keep the archive and any build output outside the extraction. We recommend Python 3.11 or newer with assertions enabled and a C++17 compiler. This version uses a compiled recurrence for r up to 97. The default executable name is g++. Set CXX to a compatible compiler executable if needed. The tested Linux system used Python 3.12.16 and g++ 14.2.0. The earlier 16 checks also passed in reported tests of the first draft with Python 3.10.12 and g++ 11.4.0, and with Python 3.13.18 and g++ 13.3.0. The four new checks in this release were tested here with Python 3.12.16 and g++ 14.2.0. From the directory containing this README run

~~~sh
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.193_distribution.zip
~~~

The last two commands are alternatives. Both compare the manifest and run 20 checks with recorded outputs. The last also compares all members with a specified ZIP. After installation, replay needs no network or TeX. At most three checks run in parallel. With RLIMIT_AS, Python processes are limited to 1,500,000,000 bytes or a lower inherited limit. This limit is inherited by their compiler and C++ children on Linux. Keep the whole task within 27,500,000,000 bytes. On other systems enforce the total limit externally. Run only in a trusted environment.

## How to inspect the finite proof

Every table is tab-separated and starts with a header. The entries in data/terminal192.tsv are unchanged from [1]. The two enumeration scripts retain their historical names. They share the earlier mathematical exclusions. The cutoff q ≤ 30 uses the result in [1], with no repetition of its 192 projection tests here. The terminal notion stays fixed throughout. The four exclusions are applied in the order of page 15. The two new finite tests both start with the 37,899 remaining triples. Their sets overlap in 24 triples. The final 37,130 triples in data/remaining193.tsv are sorted lexicographically in e, m, q, i, j, r, k order.

The projection table data/projection193.tsv gives e, m, q, the maximum number of factors L, the minimum variable index low, the retained dimension, the number of nonzero prior rows and the rank before adding the target. The target increases the rank by one. The two methods share the coordinates but construct and reduce the matrices differently. In the complementary calculation, each log gives the triple, i, j, r, k, row count, rank, determinant modulo the indicated prime and seven selected row numbers starting at one. Rows are ordered by increasing tail weight, then by the recursive order in moments193.cpp. The proof uses 65537. The separate replay at 65521 uses the same recurrence and code. A third run modulo 65519 evaluates the same row and column sets using the shifted moments before changing coordinates. It shares the selection and the residue criterion.

| Check | Method and scope |
|---|---|
| bounds193 | Test the cost formulas through n = 500 and count distinct masses for 12,393 examples. |
| cliques193 | Reconstruct the residual conductor by a rational linear system, then use inclusion and exclusion on samples for 36 identities. Also check 119,684 parameter choices. |
| sampling193 | Enumerate unordered slots within each labelled block. Recover the residual powers by (12) and leading-term reduction for the same 36 examples, and rescan the 119,684 parameter choices. |
| descent193 | Forward addition for the two semigroups, exhaustive positive products and the reduced minimum formula. Includes 3,100 sharp examples. |
| search192 | Rebuild the original screen, closure, terminal table and 76,636 arrows. Check the new sharp inequality, including 29,003 equalities. |
| lattice192 | Rebuild all three sets by intervals and addition tables. Compare the digests and all 422 group rows. |
| screen193 | Compare two expressions for the new bounds and subset masses. Verify table equality and the two rank-test selections. |
| moments193 | Compile the centered recurrence, eliminating the largest part first. Prove full column rank for 554 cases at 65537. Recheck each minor using an integer determinant of the reduced entries. |
| minors193 | Recompute the 554 selected 7 by 7 determinants at 65537 from the shifted recurrence in [5, (5)]. Expand the rows by the binomial theorem. Replacing the centered column basis by shifted products is unit triangular in increasing weight. Compare the residues with moments193.log. |
| second193 | Repeat at 65521 with the same input selection and recurrence. |
| shifted193 | Recompute all 554 ranks from the shifted recurrence [5, (5)] using binomial translation and separate elimination at 65519. This supplementary check adapts the program in [2] and uses the list of triples in moments193.log. |
| rank193 | Column construction and integer ranks over the rationals for 239 cases. Check scaling by binomial expansion. |
| sparse193 | Row construction and sparse integer elimination with content removal on the same 239 projections. |
| mixed193 | Expand 32 scaled polynomials (222,564 nonzero terms), check their two highest coefficients, compare 96 rational ratios against the reflected matrices and verify 33 pairs of odd N and prime through N = 25. Both values of p are used per pair. Polynomial sizes cover all N from 2 to 8 and odd N from 9 to 25. |
| triangular193 | Recover (34) at x = d through d + N by triangular evaluation of (31). Compare every coefficient of all 32 polynomials against mixed193, and test valuations term by term. The two methods share FLINT and (34). |
| stars193 | Rational polynomial gcd tests on 2,784 real allocations for the fixed map. Check the full fiber obstruction on the degenerate cases. |
| chart193 | Reconstruct the allocations and compare 1,768 distinct triples of projection polynomials by remainder interpolation over the field of 65,537 elements. |
| direct193 | In the chart z = 2 + 1/u, factor the quartics over the rationals, use remainders and solve for Q by a cross product. Substitute at the second point directly, checking all 2,784 allocations, including the point at infinity. |
| documents | Check metadata, bilingual displays, pages, equation numbers, logs and links. Optional comparison with fresh builds below. |
| tamper193 | Test single changes, deletions, an extra file and aligned changes to displayed formulas in memory. Replace each table heading and recompute the manifest to isolate the schema checks. |

The tests for general formulas illustrate their proofs. The finite ranks and valuations are part of the stated results. Two primes or implementations that share assumptions do not constitute independent mathematical review. This preprint has not received third-party peer review. The manifest checks file consistency, not authorship.

## Rebuilding the English paper

Use a separate build directory. On a system with pdfLaTeX, the fonts and packages listed in the preamble, run these commands from the root of the clean extraction.

~~~sh
build=$(mktemp -d)
cp paper.tex "$build/"
(
  cd "$build"
  export TZ=UTC SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
  for pass in 1 2 3; do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.193_EN paper.tex || exit 1
  done
)
python -B code/documents.py "$build/GST_v3.193_EN.pdf"
~~~

The last command compares text, external links and rendered RGB at 100 and 200 dpi. For a byte comparison with the original build, add --strict to documents.py with a build path. This optional mode depends on the precise TeX installation, fonts and package versions. The original used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). The first draft was also compared page by page under pdfTeX 1.40.25. A different engine or package build may give a different byte digest. In particular the original TeX version is a record of the build environment, not a requirement for running the checks. The distributed PDF is the stored standalone copy. Storage may add file-level provenance metadata. Both the original and distributed digests are recorded below. The optional rebuild comparison checks text, URI annotations and rendered pages separately.

- Original build SHA-256 is 327779692046cb0c97f366eec41995f569b31aab5a23da8ab6059c660cc40898
- Distributed PDF SHA-256 is 510ded0f2777e795d9544eeaf97b1985fe4c9e7cc93cbf591d1b8810596bec4c
