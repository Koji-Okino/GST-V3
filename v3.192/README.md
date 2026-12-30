# Generative Structural Theory v3.192 — Algebraic Bounds for Laurent Coefficient Dependence, Multiplier Ranks and Residual Stars

Final distribution · Preprint · 2026-12-31 · DOI 10.5281/zenodo.25778047  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## Scope

The fixed-index theorem replaces the period argument of [1] with formal residues and a bound on rank growth. At index six the sufficient bound for m is 905. This leaves a finite decision problem. Combining descent with monomial projections settles all triples with q at most 30 at that index. The other 88,573 terminal triples are a sufficient test set. The full mixed criterion and the unrestricted conjecture are open.

For the one-exceptional-node ideal, at most one weight per triple can require an additional computation. The bound on final rows does not cover the intermediate matrices. The test for six residual stars fixes the map and matching factors. The fixed example does not exclude any entire profile.

The archive contains 42 files including SHA256SUMS.txt for the other 41. The English PDF has 38 pages. Its source is paper.tex. The Japanese proof PROOF_ja.md has 943 lines. The bibliography and registration fields are in ZENODO.md. Reference [4] is the corrected v3.188. For the degree five relation in [6] see also arXiv:1304.0114v3, equation (1.2). The paper derives the needed filtered form in equations (16) and (17).

The series repository is https://github.com/Koji-Okino/GST-V3. Preserve the filenames, directory structure and LF endings. Keep the archive and any auxiliary files outside the extraction.

## Proof and verification notes

- Theorems 1–4 and the 60 numbered and six unnumbered displays retain their statements and formulas. Page 8 gives the denominator count and the possible extra pole in Lemma 2. Page 10 makes the decomposition by pivot degree explicit. Pages 12–17 detail the second differences, multiplicities, floor estimate and two cases of the rectangular quotient.
- Page 18 traces each line of (31) to its source and excludes the mixed pairs with k equal to six or seven before descent. The two enumerations check that the screen has minimum k equal to eight. A strict decrease in k is also checked on the 76,636 arrows of this finite screen. The general argument uses only nonincrease in k and strict decrease of the sum of the generators.
- Pages 22–23 count the rows and expand (36) as a sum of Koszul relations. For the determinant after (47), each row has the opposite sign from (43). This fixes the value and sign of the determinant used in both implementations. The rank and the set of zeros are unchanged.
- Pages 36–37 specify the branch values and count the exclusions in the fixed example. Among excluded sign patterns, 144 matrices have rank two. None of those patterns is admissible for the six profiles. The three interpolation methods share the geometric hypotheses.
- The additional checks are cross192, bareiss192 and hermite192. Their data and mathematical assumptions are shared with the main calculations. All dependencies used in the proofs are identified in the paper. The five earlier GST papers are cited results.

## Reproduction

Use a clean extraction. The tested system used Python 3.12.16 on Linux. We recommend Python 3.11 or later with the dependencies below. Python 3.10.12 also passed the earlier twelve checks on the first draft. The three additional checks in this release were tested with Python 3.12.16. Run from the directory containing code, data and results. Assertions must stay enabled. No compiler, TeX installation or network access is needed for replay with the dependencies installed.

~~~sh
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.192_distribution.zip
~~~

The two replay commands are alternatives. Both check the manifest and run 15 checks, comparing the outputs against the recorded logs. The second also compares every file with the ZIP. At most three checks run at once. On platforms implementing RLIMIT_AS each Python process is limited to 1,500,000,000 bytes or the lower inherited ceiling. The overall job must stay within 27,500,000,000 bytes. On platforms without this facility set an external limit.

## Calculation guide

Run a single check with python -B code/NAME.py. All input tables use tabs with one header. All rank certificates use exact arithmetic. The finite examples for the general lemmas illustrate the proofs.

| Script | Method and scope |
|---|---|
| pole192 | Check (9) and the signed simple-pole coefficient by Taylor and Laurent expansions at 36 rational configurations. Check 5,050 cost sums and 10,000 instances of (27). |
| words192 | Test 44 rational configurations with n from 1 through 6. Check 11 formal examples of the filtered Witt identity and the initial linear coefficients where applicable. The four node models need not all come from degree e polynomials. |
| search192 | Enumerate by generator pairs and complement indices. Compute all 76,636 arrows and test the closure in increasing order. The first three data lines give counts, separate maxima in e m q i j r k order and SHA-256 of the lexicographically sorted integer tuples separated by single spaces and terminated by LF. The final 422 lines give group counts. |
| lattice192 | Enumerate by intervals and semigroup addition tables. Compare all three digests and all group counts. Both enumerations check terminal192.tsv with all 88,765 terminals. The two programs share the mathematical filters. |
| project192 | For every terminal with q at most 30, recompute the projected rows in (32), checking every nonzero coefficient by binomial expansion. In projections192.tsv the fields after e m q are the length bound L, smallest part a, dimension, number of prior nonzero rows and prior rank. The new rank is always one greater. Filter terminal192.tsv by q greater than 30 to obtain the remaining 88,573 tests. |
| small192 | Recompute the 68 cases with q at most 22 in the whole weight space using the recurrence from [1]. The last three entries of each data row are ambient dimension, rank before and rank after. Both rational computations use FLINT for exact ranks. |
| layers192 | Check ten polynomial factorizations by multiplication, apply the denominator restriction and verify 3,455 determinants by integer expansion and rational product coordinates. Compare eight examples with 62 generator weights from [1]. Check lifted row ranks on 2,422 triples. |
| differences192 | Compare the original centered differences with the polynomial transform at 270 rational configurations through p equal to nine. This includes 54 checks of the boundary kernel at R equal to one. |
| jet192 | Use principal parts at the 12 roots for the fixed example, modulo 10009. Of 49,152 ordered label and sign choices, 4,224 are excluded by the stated profile constraints and the other 44,928 have rank three. |
| profiles192 | Recompute the six stars from the 51 inputs of [2]. Verify the twelve roots over the Gaussian rationals. Interpolate the remainders and use a separate elimination modulo 65537 with the same mathematical conditions. |
| cross192 | Build 192 projected and 68 full coefficient matrices by row-wise binomial expansion. Use sparse integer elimination over the rationals, separate from the FLINT ranks. Evaluate the 54 kernels of (46) in the original pair coordinates with an extra pair. |
| bareiss192 | Rebuild the ten determinants by the weight recurrence and fraction-free elimination. Remove the listed factors by exact division. Check the 3,455 remaining evaluations modulo 1,000,000,007 on the original product coordinates. Both symbolic implementations use FLINT for arithmetic. |
| hermite192 | Use cubic Hermite interpolation and the free quartic term at the singleton points. Eliminate seven variables over the Gaussian rationals and compute ranks by Gaussian integer minors for all 49,152 patterns. |
| documents | Verify the two sets of displayed equations, metadata, tables, page labels, external links and selected log entries. Compare the stored PDF with optional build paths as below. |
| tamper192 | Detect each single-file change and deletion, an extra file and edits to numbered and unnumbered displays in either or both languages. These are controlled tests in memory. |

For the six stars use rows 3, 5, 8, 11, 13 and 16 after the header of boundary190.tsv. Rows 5 and 11 give the one-curve bound. Verify the determinant identity, degrees, primitive factors, coprimality and independence before accepting a candidate. Replaying the distribution does not reprove the general lemmas, repeat the calculations of cited versions or provide independent peer review.

## Rebuilding the English paper

Use a separate build directory. On a system with pdfLaTeX, the fonts and packages listed in the preamble, run these commands from the root of the clean extraction.

~~~sh
build=$(mktemp -d)
cp paper.tex "$build/"
(
  cd "$build"
  export TZ=UTC SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
  for pass in 1 2 3; do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.192_EN paper.tex || exit 1
  done
)
python -B code/documents.py "$build/GST_v3.192_EN.pdf"
~~~

The last command compares text, external links and rendered RGB at 100 and 200 dpi. For a byte comparison with the original build, add --strict to documents.py with a build path. This optional mode depends on the precise TeX installation, fonts and package versions. The original used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). A different engine or package build may give a different byte digest. In particular the original TeX version is a record of the build environment, not a requirement for running the checks. The distributed PDF is the stored standalone copy. File-level metadata can change on storage. The optional rebuild comparison checks text, URI annotations and rendered pages separately.

- Original build SHA-256 is ca147a9b936f210eb9be6927a033dd0ff554bd965bbbf7d0daa2232a97101390
- Distributed PDF SHA-256 is e53f92ee09548dc6e848513cab3e1506a8b79a124d52369dae6c6df6676facb6
