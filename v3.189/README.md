# Generative Structural Theory v3.189 — The Fifth Laurent Coefficient, Mixed Multiplier Ideals and Quartic Interpolation

Final distribution · Preprint · 2026-12-30 · DOI 10.5281/zenodo.25757894  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

The paper is GST_v3.189_EN.pdf, with 41 pages, seven theorems and 66 numbered displays in five sections. The source is paper.tex. The Japanese proof has 969 lines in PROOF_ja.md. ZENODO.md contains the registration text. The package has 64 files, with 63 digests in SHA256SUMS.txt and 22 checks. There has been no independent peer review or comprehensive novelty assessment.

## Changes after review

All 66 numbered equations are unchanged from research draft 02. Theorem 2 now gives the count after the overlap check. The English and Japanese texts specify homogeneous lifts in (19), justify coefficient extraction in (21), separate the local notation around (22) and (23), and give the common factor in (26). They explain centering in the two-tail presentation and display the weight-nine coefficients for the exchange at (i,H,M) = (2,4,7). In Theorem 6 the bound z ≤ 2 applies only to feasible allocations. Theorem 7 explains the multiplicity bound, the real descent and which residual-root result enters the pole estimates. Finiteness leaves open whether the tangent space vanishes and whether any candidate is realized.

The organizing convention for Sections 3 and 4 is C = R / I, distinct from the indexed dependence condition in Sections 1 and 2. The paper is a preprint. The source and verification materials record the review changes without implying external certification.

## Results and scope

The starting point is the corrected distribution of v3.188. The cutoff in its equation (26) is M-i+1, reproduced and proved in equation (33) here. This distribution supersedes both research drafts. No result of a draft is used as an external premise.

- Sections 1 and 2 work with coprime m > e over characteristic zero. The rectangular basis and the weighted assignments give tests for arbitrary h < e. With e at least 6 and q > m a gap, the fifth-coefficient criterion holds for all pure gaps. The intermediate table screen189.tsv contains 17,875 mixed triples. One rational check leaves 17,874 unresolved triples in open189.tsv. This is a finite reduction. The table contains no assertion of failure. The noncoprime theorem of [1] is unchanged.
- Sections 3 and 4 compute the Hilbert series when r=iH+M and q>0. The intersection starts in weight H+2i+1 and is one dimensional there. The full minimal lists cover M <= 2i with H >= 2(M-i), and M >= 2i+1 with H >= 2i, including the deletions in Theorem 5. Smaller H can require further elimination.
- Section 5 excludes five of 404 profiles. Keep leading zeros in all profile strings. Each has five singleton degrees followed by ten pair degrees in lexicographic order. The n=12, E=8 cubic test starts with the original 54 rows. Its failure requires a nonzero fourth coefficient. Only the separate matching test reduces this set to 52. Theorem 7 gives a second-order obstruction and finiteness for this group. The realizability of the 399 remaining profiles is open.

## Running the checks

Extract into a new directory and run from that directory. Keep the archive outside it. Use Python with assertions enabled, bytecode disabled and the dependencies installed outside the tree. Tested on Linux with CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6.

    python -B code/replay.py --full --archive ../GST_v3.189_distribution.zip

Without the archive, omit the last option and path. The driver checks the exact tree and SHA256SUMS.txt, then compares the outputs of twenty-two scripts with the logs, normalizing CRLF. It uses at most three concurrent workers. Each Python process applies the lower of the existing soft limit and 1,500,000,000 bytes of virtual address space on systems with RLIMIT_AS. With one driver and three workers, these ceilings sum to at most 6,000,000,000 bytes. The overall calculation budget is 27,500,000,000 bytes. On systems without RLIMIT_AS use an external limit. No network service is needed. Each script may also be run separately.

## Document checks and deterministic typesetting

    python -B code/documents.py

This checks the metadata, equations, counts, classification tables, external links, page text and distributed PDF digest. For a fresh build, set TZ=UTC, SOURCE_DATE_EPOCH=1798588800 and FORCE_SOURCE_DATE=1. In a separate clean directory containing paper.tex run the following twice with pdfTeX 1.40.26 and the packages in the preamble.

    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.189_EN paper.tex

From the extraction root append the fresh PDF path to the documents.py command for a comparison of page text, external links and renderings at 100 and 200 dpi. Add --strict to require the original build hash as well. A different TeX installation can change PDF bytes or typesetting. The distributed PDF and the file inside the archive are identical. A serialization step can change the raw bytes without changing the visible output. The strict test applies to the fresh TeX output. For example, comparison with a build from pdfTeX 1.40.25 can pass the page tests yet fail the original hash test. A matching rendering and a different raw hash are reported separately when --strict is used.

- Distributed PDF SHA-256 38507621ec3f0ba863aed0c5c68db4d190a7586e2382fff35cf35850d7181e4e
- TeX output SHA-256 ae21d02dc5671d7cda28c4581cd89601ace542756e76048f61175ae8b339add3

## Checks used by the proofs

    python -B code/large189.py
    python -B code/reduce189.py
    python -B code/carry189.py
    python -B code/profiles189.py
    python -B code/boundary189.py
    python -B code/reverse189.py

large189 constructs the seven minors and certifies the six rank tests and the additional test at e=6. It treats the 3,110 triples with m below 24 and k at least 24 by projection, truncated reduction and a direct exception. The direct test concerns (7,19,20). profiles189 checks the real matching obstruction, while the two traversals use the same local geometric conditions and opposite directions. The geometric proofs require the cited results, even though replay needs no earlier archives.

## Proof calculations and supplementary checks

- cross189 reconstructs the seven differential rows term by term on exponent tuples, comparing 3,122 terms. It shares the extraction of the scalar coefficient matrices with large189, then chooses alternative rows and uses fraction-free polynomial elimination, keeping every removed factor. The minor degrees can differ between the two calculations. Both certify full column rank for integer q at least eight.
- reduce189 enumerates the fifth-coefficient complement after the theoretical tests, then tries projected coefficient matrices for all 234 pure cases and a subset of the 18,454 mixed cases. It certifies all pure cases and 579 mixed cases by (28). For mixed cases the extra calculation is limited to q <= 85, 210 columns and 4,000 rows. For pure cases it tries the cutoffs 5 down to 2 and up to 3,000 columns. These choices affect only the finite remainder. projection189.tsv records the least index of a retained variable, the matrix sizes and both ranks. The pair_rank field includes only explicit relations among the first list of columns.
- carry189 compares the residual list of Section 2 with the fifth-coefficient checks in the corrected [1]. Exactly one row, (7,9,24), is already known to be independent. Its rational rank increase is checked afresh. Removing this row gives 17,874 cases for further work. The rational rank check (189 to 190) enters Theorem 2. The 17,875 rows of screen189.tsv reproduce the earlier draft’s open189.tsv byte for byte. The new open189.tsv omits the overlap. The table has 8,944 rows with j=1, 865 with i=1 and 8,065 with both indices at least two. The actual k values range from 6 to 22 within the theoretical window 5 through 23. The supplement also applies the coefficient kernel calculation to 18 further boundary examples of Theorem 5, testing 175 generator weights and checking for redundant generators up to the unshortened final product weight.
- audit189 enumerates backwards from (e,m,q) by a congruence and checks all 18,688 entries in the two tables. It reconstructs all 813 certificates with an exponent-vector recurrence and a second prime. Both programs use the same theoretical bounds, rank argument and FLINT library. The second computation is a cross-check.
- slots189 checks the weighted assignments on four small examples. meet189 checks 2,757 series, 430 lifted identities and 88 coefficient differences. quartic189 checks four groups of identities. These examples and symbolic verifications supplement the general arguments.
- mixed189 computes 401 ranks over the rationals directly from Laurent multiplication in 15 quotients. tail189 expands the auxiliary identity in 6,981 rational examples using generalized binomials. generators189 computes the truncated node kernel modulo earlier generators and the second tail in the free coefficient ring. In 14 examples it checks 121 generator weights through the last predicted weight. These finite tests supplement the general proofs.
- allocations189 counts the allocations separately by a generating series. compare189 compares the two multisets including each complete walk and decision. It uses both traversal scripts. These programs share the event rules.

Regenerate all six tables in a separate directory and compare with results/.

    python -B code/profiles189.py --out ../tables189
    python -B code/reduce189.py --out ../tables189
    python -B code/carry189.py --out ../tables189

## Additional checks included in replay

- small189 constructs the minor rows as coefficient vectors, enumerates 3,110 gaps by counting decompositions of the complement, and checks projection and the 112 remaining six-stage reductions over the rationals. It also verifies ranks 11 to 12 at (7,19,20) and 189 to 190 at (7,9,24) using the multinomial formula.
- pairing189 uses the recurrence in [3, (6)] to compute rational matrices for complementary weights. It shares the examples with mixed189 and uses the residue theorem. Its 401 ranks check the formula without Laurent reduction in the original quotient.
- exchange189 computes the weight-nine kernel at (2,4,7) over the rationals in the truncated node algebra. With leading terms normalized to b9 and b4 b5 before truncation the coordinates are 36/7 and -36/49. The image has rank 11 on 12 columns.
- jets189 checks 72 local examples for moving marks of order 1 through 12 by integer determinant calculations modulo the square of the deformation parameter. Four of the five values define the cubic in these tests. No global solution or simultaneous cubic interpolation at all five values is assumed. These local checks do not prove the general pole estimates.
- tamper189 calls the same inventory and display checks as replay and documents on in-memory mutations. It changes or removes each file in turn, adds a file, and alters each of 66 displays in either language or both. The normalized display digest detects the simultaneous changes. These are consistency tests against accidental edits.

## Optional further checks outside the 22 scripts

    python -B code/symbolic189.py
    g++ -O3 -std=c++17 code/projection189.cpp -o ../projection189
    ../projection189 < results/projection189.tsv

Keep C++ assertions enabled. Use an external memory ceiling for the compiler and executable. The symbolic test includes small189 and can take several minutes. It reconstructs the scalar matrices, including the second-order Newton expansion for e=6, then checks polynomial minors by fraction-free elimination and restores removed factors. The expected ranks are 14, 10, 4, 2, 2, 1 and 50. The minor choices and corresponding polynomial degrees can differ from those in the paper. With the row choices in symbolic189 the expected degrees of the common divisors are 106, 68, 18, 14, 12, 2 and 409. The C++ test verifies both ranks and the zero product in (28) for all 813 rows using the prime 65521. The expected counts are 234 pure cases and 222 nonzero relation ranks. It uses the supplied projection indices and the same mathematical rank criterion, with its own elimination code.

## Points for further verification

1. Check the rectangular injection and the repeated-root symmetrization. Check the specialization at two moment divisors and the lowest-degree argument independently of the finite table.
2. Check the falling factorial identity, separation of the principal block, the exceptional case i=1, and the individual degrees. Trace the scope of (27) and the finite bound 254. Recompute (28) using the last-column condition.
3. Check the cutoff b_M, the top filtration layer, the first intersection and the exchanges in weights 4i+1 and 4i+2.
4. Revisit the local geometric input shared by both traversals. In Theorem 7 check moving marks over the truncated ring, removal of source motions, pole estimates, the fifth power sum and descent to real classes. Distinguish obstructed first variations from vanishing of the tangent space.

## Direct dependencies

The three input tables in data/ are byte copies from results/ in [1]. Replaying the original archives is separate from the 22 checks of this distribution. It tests reproducibility in the stated environment. The cited results are used as inputs. The main dependencies are listed here in the order of the bibliography.

- [1] provides the coefficient implication, the mixed node presentation and normalized generators, and the real event rules. Its corrected equation (26) is proved again in (33).
- [2] supplies the centered derivations, low-weight comparison and pure quotient.
- [3] supplies the minimum monic degree, the residue functional, and the moment determinant and specialization bounds.
- [4] gives the homogeneous minimum-weight statement and the local matrix argument at a crossing.
- [5] gives the reciprocal residue identity used in Section 5.
- [6] supplies the local classification when cubic interpolation and exact pole orders are available, and the differentiation rule.
- [7] provides the differential and degree estimates, as well as the four-label factor count.

The following identifiers are SHA-256 digests of the actual archives.

1. GST_v3.188_corrected_distribution.zip  4aa2ea0e6b0480cece29e4910654377eaa045a8c496966c70e3f77314cce371b
2. GST_v3.187_distribution.zip  32326a4aac173a0d58f85b4e1dfbeef57d3179705bf2fae835f7b0d080984128
3. GST_v3.184_distribution.zip  d40eb8f4ee04ea5340c35f2fab814b0c8e2a54b3eafefae47150799dc3bb484d
4. GST_v3.186_distribution.zip  31dbd4b534f9ef2c24e178a2117cb3a1e52435beb579416e3a87df28844c0496
5. GST_v3.183_distribution.zip  958889bc50a39cfc0efdaf151d6c6a478bdb921fef006230e77f1658ae0919be
6. GST_v3.174_distribution.zip  26f2bc56950037fb62232a37021bda57a7fe9677372fb007c817a36965f9068a
7. GST_v3.173_distribution.zip  7d0a5df0776ba6768057fbb280a138f9639a880e3248e910618a0caf7afaf9da
