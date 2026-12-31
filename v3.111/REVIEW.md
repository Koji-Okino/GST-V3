# GST v3.111 | Proof review and release notes

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25476365

## Scope of record 126

Record 126 concerns research draft 01. It reports one presentation issue and no mathematical correction. The draft already used PREPRINT in its running header. The final version retains the header and uses the release filenames. The original draft and review record remain separate. All checks described here form part of manuscript preparation. No external peer review is claimed.

| Method in record 126 | Scope |
| --- | --- |
| Derivation from the text | Contact and height conventions, the face and clique arguments, the logarithmic derivative test, the subdivision cover, resultant signs and the comparison of lengths at the boundary. |
| Exact recalculation with separate programs | The 51 and 26 input words, 11 projections, 16 endpoint relations, 30 main representatives, the five corrections, the last pair, the resultant certificate and the finite projection modulo 101. |
| Alternative cut order | A separate subdivision covered the last class with 544 rays, including the unchanged groups. The same certificate was nonpositive on every ray. |
| Limits | The review treated earlier results as inputs. It did not execute the distributed programs, use the archived permutations to regenerate the subdivision, rebuild the PDF or examine the subsequent revisions. |

The review reports detection of 22 targeted changes and acceptance of eight controls. Three unrelated changes were outside the detection count. No checker failed on its first recorded run. A preliminary assembly step stopped at a truncated line range. The range was corrected before producing the checker.

## Clarifications in the final text

- Sections 1 and 2 specify the reflection, contacts on a partial factor at its own stationary mark and the count of equations. The reflection is the involution on the parameter and the labels, so exclusion of a representative also excludes its reflection.
- Section 4 explains cancellation of shared factors when comparing the orders of two nonzero reductions. Section 6 uses (21) to distinguish two valid choices of reference mark. The two height certificates use different conventions. The weights in each file must be evaluated with the corresponding convention.
- Section 8 gives the multiplicity calculation in (28) and a termination argument. The proof only requires a cover of possible contacts. No minimality or uniqueness of the subdivision is assumed.
- Section 9 makes the transcendence hypothesis explicit in Corollary 1. Section 10 spells out the nonzero minor of order 92. Section 11 specifies the scope of the tangent level bounds.
- The 45 numbered displays, all input data, both certificate files, all six result tables and the registration text are unchanged. Titles and DOI strings for the six direct references were compared with the six earlier distributions.

## Resolving the two counting questions

For `001222222`, deleting only the nine identically zero rows from 44 gives the 35 recorded equations. Counting distinct rows gives 30 and computing the rational rank gives 21. The row convention is specified in Section 2 and in the README.

The three orders below refer to `111212221`. Each triple gives the number of distinct nonzero cones, terminal cones and distinct terminal rays at the indicated mark. The last two columns include the 27 rays at I and 19 at O.

| Computation | G | K | M | Total rays | Negative / zero / positive |
| --- | --- | --- | --- | ---: | --- |
| Section 8, stored permutations | 567 / 95 / 32 | 843 / 141 / 37 | 29,453 / 3,330 / 434 | 549 | 502 / 47 / 0 |
| Optional lexicographic run | 566 / 95 / 32 | 843 / 141 / 37 | 29,459 / 3,327 / 434 | 549 | 502 / 47 / 0 |
| Separate calculation reported in record 126 | 565 / 95 / 32 | 774 / 140 / 37 | 28,306 / 3,232 / 429 | 544 | 497 / 47 / 0 |

The first run visits 30,863 distinct nonzero cones and has 3,566 terminal cones. The second visits 30,868 with 3,563 terminal cones. These two runs give exactly the same sorted table. Record 126 used a separate choice rule and found a different cover. Its 544 rays are reported here for comparison only. The distributed proof uses the first row. The score with 21 differences and ten resultant terms has sum at least 1544 times the positive height of B, contradicting local nonpositivity.

## Release checks and reproducibility

The incoming archive and PDF matched their supplied digests. All 43 draft members were compared with the extracted files, and all six inherited files were compared byte for byte with v3.110. The unmodified replay reproduced six logs and six tables. Its output includes the branch counts in `fan_check.log`. The release adds a check on equation counts and reconstructs the sorted-column digest in `audit.py`. The optional `--lex` test uses the same subdivision program. The two finite projection calculations share the polynomial definitions in `lifted.py`.

The local TeX installation initially lacked the generated format and the full map for scalable fonts. A local pdfLaTeX format with English hyphenation and a map including the URW fonts restored the original draft digest in both clean builds. In a preliminary release proof an inline reference to (10) ended at the right margin. The document checker counted it twice. The checker now identifies display tags on separate lines and compares the six unnumbered displays as well. The sentence was shortened in the final text.

In a temporary copy of the release, the audit, document, PDF and manifest checks passed on unchanged input. The checks detected seven separate changes to the example row count, the sorted-column digest, a final score, an unnumbered display, the registration DOI, the PDF digest and a certificate weight. These tests are separate from the fault tests in record 126.

The two final builds are byte-identical. Storage changed the PDF bytes. The copy retrieved after storage is the distributed PDF and agrees with the builds on extracted text and RGB pixels at 100 dpi on every page. The digests below distinguish these files.

| Source | SHA-256 |
| --- | --- |
| Research draft 01 archive | `4bc8a48fbff840adba759cc233a9ad12631df2d1998bb3c0a17088b6a191e9f4` |
| Research draft 01 PDF | `84baac71c6ee39e5d0993e6053e7d892b00c93bd62dcad6a1c5662744010be75` |
| Research draft 01 typesetting | `d4139bdb13eade335001dc6faf3dd1112661c59a778ef0335e6c1f2d03c76fed` |
| Record 126, kept separately | `d304ff09c91e01f9ff6dee6841dbb1b8a92b97e7a339ef216606878f2bcd640f` |
| Release typesetting | `fa3653b4417097401678c2c42259a6887d950250ab867c4cb97cb40128794f99` |
| Release PDF | `71b45cf4bfb0148d9e2270ab1b7dc3c8d26d36c9a6753bfc2b0f7fa3855e827c` |

## Development history

- Preliminary searches used a compiled cone routine, floating-point linear programming and trial orders of inequalities. Only the exact integer certificates are used in the supplied replay. The unrefined height test with first derivatives left two classes. Testing maximal cliques alone did not finish the reduction. For the first of these classes local corrections to a single height form sufficed.
- A large exploratory optimization over branched blocks exhausted its process allocation. Several preliminary subdivisions were stopped at a search cutoff, including an early run on M and trials on I,O. Partial lists were excluded from the proof. The final calculation reruns G,K,M to completion and keeps the entire I,O groups. The independent check of the expanded final score starts from the regenerated sparse columns.
- Before the resultant bound, uniform local contacts passed the first derivative relaxation. An attempted specialization argument mistakenly made the scalar λ vanish for those contacts. Its order there is zero. That argument was discarded. A separate local computation at zero did not exclude the whole word and is unnecessary for the final proof. Exploratory second-derivative tests and an alternative square-specific search are also unused. In the latter, a reversed weak inequality and a specialization sign were caught during exploration.
- A preliminary degree calculation used a different cubic and a boundary substitution that dropped i from I₁. That approach was discarded. The present calculation uses I₁ = X + i + z, including in (36), and no multiplicity from the discarded calculation.
- During certificate preparation a temporary cache reader could not import the contact module. Correcting its module search path resolved the error. No binary caches are inputs to the distributed verifier. A formatting comparison in the unused specialization check also required expansion of both sides. The final checks use regenerated tables and exact polynomial arithmetic.

## Limits

The computations use earlier sign restrictions, the incoming list from v3.110, the normalized equations and the cited geometric bounds. The proofs of those earlier results have not been repeated in full. The present certificates establish necessary conditions. They do not settle the existence of a realization, finiteness of the real set, exclusion of all fourteen-root vectors or the universal degree-nine inequality.
