# Generative Structural Theory v3.194 — Grouped Conductors, Equality in Semigroup Descent and Residual Stars

Final distribution · Preprint · 2026-12-31 · DOI 10.5281/zenodo.25783921  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

The English paper contains seven theorems, one proposition and 76 numbered displays on 32 pages. The English source is paper.tex. The Japanese proof is PROOF_ja.md (943 lines). The archive contains 43 files, including SHA256SUMS.txt for the other 42. ZENODO.md contains the proposed record and the four references used in the paper. Series repository https://github.com/Koji-Okino/GST-V3

## Main results and open cases

For n = h − 1 the sufficient bound on m in Theorem 1 has leading term 4n³/27. Among coprime mixed gaps a quadratic bound holds when e/n stays above one by a fixed positive margin. One admissible constant for e ≥ (1 + δ)n is Cδ = 8 + 2 max(1, 3/δ). The optimization is over the block construction in Section 2. Optimality among all conductors or all sufficient bounds remains open.

Theorems 2 and 3 classify equality in a single descent, give arbitrarily long sharp chains and strengthen the length bound in a separate range. These chains are examples of semigroup inclusions. No failure of the coefficient criterion is known from them.

At index six, Theorem 4 proves the criterion whenever m ≥ 124, k ≤ 9 or q ≤ 40. For coprime generators, r ≤ 118 also suffices. Of 37,130 input triples, the conductor test removes 3,214 and the rank test removes 845. The tests overlap on 19. The conductor alone leaves 33,916 and the rank test alone leaves 36,285. Together they leave a sufficient test set of 33,090 triples in 340 groups. Of these, 108 have k = 10. Neither the general sixth coefficient nor the unrestricted criterion is settled.

Theorem 5 requires H³ to divide (2N−3)!! and N ≥ 57 at any new exceptional rank. A proposed extension of [1, (40)] fails for infinitely many sizes. The specialization at N = 39 has a cancellation with nonzero scalar. Theorems 6 and 7 classify degenerate pencils and exclude their real realizations in the six starred rows. The 393 open profiles in [4] include 51, 221 and 121 at residual degrees 8, 10 and 12. All six stars belong to the first group. Their respective bounds of 7, 5, 6, 3, 5 and 4 hold after fixing the labeled profile, quadratic map and matching factors, modulo translations and common scaling. Realizability remains open for all six.

## Changes since the first draft

The expansion just before (66) now reads `(L_h-L_i)E-z(L_h+L_i)O`, as follows from (64). The two linear forms can be chosen independently, so (66) and all seven theorem statements stand. The 76 numbered displays are unchanged. Section 3 explains the individual degrees in the noncoprime reduction, the rounding that gives 124 and the explicit quadratic constant. The checks now compare all selected matrix entries and include triangular inversion and a profile recount. These additions have been tested within this release. The review of the draft predates these changes.

## Reproduction

Extract into a clean directory. Keep the ZIP and all build output outside that directory. Preserve paths, LF endings and bytes. Run the following from the directory containing this README. Use a trusted Python interpreter with assertions enabled, Python 3.10 or newer and a C++17 compiler with GNU-style options. This release was tested with Python 3.12.16 and g++ 14.2.0 on Linux.

~~~sh
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.194_distribution.zip
~~~

The two replay commands are alternatives. Both check the manifest and run all 15 checks. The second also verifies the names, multiplicity and contents of the ZIP members. The archive is self-contained after installing the dependencies. Replay does not require TeX or a network connection. CXX may name a compatible compiler executable. Set GST_PORTABLE=1 to omit the native x86 tuning flag. The compiler builds temporary binaries in a separate directory. All checks compare complete logs after normalizing CRLF output.

Use a total budget of 27,500,000,000 bytes. The program runs at most three checks at once. On systems with RLIMIT_AS a soft address-space cap of 3,800,000,000 bytes or a lower inherited cap applies per process, including the compiler and its children on Linux. Where unavailable, enforce the overall bound separately. Run time depends on the processor, compiler, memory and system load. A clean extraction can be checked with sha256sum -c SHA256SUMS.txt. Hashes are for reproducibility and do not authenticate the author.

## What each check verifies

- bounds.py compares balanced blocks with optimization over all allowed first parts. It unrolls descent as a second check of the recursion through n = 12, reads remaining193.tsv and compares the new list with remaining194.tsv. The log separates the 84 reverse-only exclusions by (i,j). The old table is imported byte for byte from [1]. The exclusion theorems used to obtain that table are inputs.
- groupcheck.py evaluates explicit block selections with global falling factorials, and separately recovers powers of the origin on 17 rational samples. Its integrated expression is used only when the denominators in that expression are nonzero.
- equality.py compares the three forms before sorting with direct minimization. chains194.py checks the sorted rule, the endpoint exclusion, two-step inequalities and sharp chains.
- center194.cpp and shift194.cpp use different recurrences from [4]. The data file ranks194.tsv contains exactly the 845 selected rows of remaining193.tsv, sorted first by r, then by the full row. It has no header. These three TSV files use columns e, m, q, i, j, r, k. The two remaining tables have headers. The separate profile table is described below.
- Each line of center194.log before the totals contains the seven input integers, the number of rows, the reduced determinant, seven one-based row numbers and 49 entries in row-major order. The final line gives the state and operation counts. Each line of shift194.log gives e, m, q, r, the last selected row, the determinant and the 49 reduced entries in row-major order. Its last line is a summary with the input, state and operation counts. Both methods use the same input and prime 65537. minors.py recomputes determinants of the reduced entries by integer subset expansion and compares all 41,405 selected entries in both logs.
- mixed_bound.py truncates the scaled polynomial by the valuation cutoff. It also solves the triangular system over the rationals at the example in Section 6. expand.py compares six full polynomial expansions with the retained coefficients. These two polynomial implementations share a basis recurrence.
- inverse194.py instead evaluates (39) on a triangular grid and inverts the evaluation matrix. It compares all retained coefficients for the 30 polynomials, with 46,548 nonzero terms in total. It shares the scalar formula, truncation order and FLINT arithmetic with the recurrence implementation.
- stars194.py checks the signed expansion before (66), interpolation formulas, determinants and forced positions over integer polynomial rings. real194.py checks the harmonic relation, derivative identity and all five cases of the final determinant. They share the reconstruction assumptions of [1] and [2].
- profiles194.py reads data/gap190.tsv, an exact copy of results/gap190.tsv from [4]. Its columns give the degree, total singleton degree, residual degree, profile, status and ten edge residuals. The check recomputes those residuals, extracts the six stars and applies the fixed-data bound from [1, Theorem 5]. The earlier classification is an input.
- documents.py checks metadata, bilingual displays, page text and links, and selected output counts. tamper194.py makes in-memory changes to test the manifest, display, sign and header checks. These checks cannot replace mathematical review.

## Rebuilding the English paper

In the root of the clean extraction, use pdfLaTeX with the packages and fonts listed in the source.

~~~sh
build=$(mktemp -d)
cp paper.tex "$build/"
(
  cd "$build"
  export TZ=UTC SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
  for pass in 1 2 3; do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.194_EN paper.tex || exit 1
  done
)
python -B code/documents.py "$build/GST_v3.194_EN.pdf"
~~~

The last command compares page text, URI annotations and rendered RGB at 100 and 200 dpi. With a build path, add --strict to check the original build digest. That optional comparison depends on the precise fonts, packages and engine. The original was built with pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). The distributed PDF is the stored standalone PDF. Its file bytes changed during storage. SHA256SUMS.txt covers the distributed bytes. The original build digest is used only for optional strict comparison with local builds.

- Original build SHA-256 is e7a52f706fec9f152889124efbf9e4898164a5a0fee271acc6f19b7408941406
- Distributed PDF SHA-256 is 05bd7655fd5ebd63ebfe70e354167faaec6dd550ef952a5bf219e3d08db22ede
