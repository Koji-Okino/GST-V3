# GST v3.110 | Proof review and release notes

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25453870

## Scope of record 125

Record 125 covers research draft 01. It reports no finding or correction. The checks were part of manuscript preparation. No independent peer review is claimed. The full record, test programs and initial unsuccessful versions are kept separately.

| Method reported in record 125 | Scope |
| --- | --- |
| Derivations from the manuscript | The covering argument, contact supports, clique preservation, the sign and scalar in (17), the two remaining reflection classes and the reduction at a common scale. |
| Exact recalculation | The 59 input words, 168 stages, 3,811 final columns, 35 pair stages and 45,909 deletions. All 6,218 records of the alternative stationary proof, the coefficient calculations in Section 6, the seven conditional stages and their 27 columns, the 36 stages for thirteen roots, and the rank and commutator calculations in Section 9. |
| Sample tests | For the order inequalities in Section 7 the review tested 3,802 admissible tuples with entries from 0 to 14. The proof in the paper uses the inequalities for arbitrary orders. |
| Reliance on cited results or reading | The input restrictions on partial splits, the earlier polynomial identities, rational recovery, parity, degree of the graph, its scheme structure, local intersection theory and the dimension arguments for proper cuts. |
| Outside the record | Running the packaged programs, typesetting the paper again and examining the changes made for this release. |

The review used separate programs. It consulted the edge logging and sweep code for output conventions and the two stationary checkers for the certificate format. The article and the registration text retain the six direct references with the same numbering as in the draft. Their titles and DOI strings agree with the six source packages. This comparison does not test DOI resolution.

## Revisions after record 125

1. Section 3 states both residual bounds at an inside mark and specifies the edge scan used for the recorded deletion counts. Each scan updates adjacency immediately. Edges incident to a lost loop are removed when reached. Section 4 specifies the valuation of the scalar ratio on ABFILM. Sections 4 and 5 give the coefficient formula for lambda and the three identities behind (22).
2. Section 6 spells out the four selected roots, the three untouched labels and the determinant count in [3, Theorem 1]. The parity statement of [2, Theorem 2] applies before that paper specializes to eleven moving roots.
3. Section 7 distinguishes the repeated edge scan from the outer iteration on vertices. Each round starts with the contact filter and builds a new graph. The stopping test compares the vertex counts before the filter and after the edge tests. The last stage therefore counts two scans to completion on freshly built graphs, each contributing 45 deletions. Both tests of the edge sequence use the same convention. The 27 columns and the conclusion agree with draft 01.

| Stage | Edge deletions in successive rounds | Total | Final vertices |
| --- | --- | ---: | ---: |
| Initial | 314 + 229 | 543 | 60 |
| T4 | 215 + 197 | 412 | 56 |
| T6 | 122 + 38 | 160 | 27 |
| T2 | 45 | 45 | 26 |
| T5 | 39 + 21 | 60 | 20 |
| T3 | 33 | 33 | 28 |
| T1 | 45 + 45 | 90 | 27 |

4. Section 8 now includes a separate recount from the 48 signed orders and 212 assignments. The two source tables are unmodified members of the v3.109 archive. The recount checks the marked sets and the entire input and output lists for thirteen roots. It takes the earlier sign restrictions and the 59 surviving twelve-root words as inputs. The selected plane lists and weights are unchanged.
5. Sections 9 and 10 explain saturation by the homogenizing variable, give the two partial derivatives used in (42), specify the open set and separate the dimension estimates for the four quadrics and the last cubics. The rank argument refers to the generic point of each retained curve. The estimate starts anew at degree 24 and uses only the two components in (41).
6. The new checks in last.py assert the round counts above. The new assertions in special.py verify both partial derivatives and the matrix row count. The replay adds crosscheck.py. The document check reads all 46 equation numbers from the PDF and checks the embedded fonts, links and preprint headings. All numbered mathematical displays, movement lists, original route data, weights, stationary certificate and registration text are unchanged.

## Checker history in record 125

The original enumeration checker compared a string with an integer. The coefficient checker used the opposite sign for a remainder. The special cubic checker made substitutions in the wrong order. The document checker assumed the Japanese text used separate displays for unnumbered English formulas. A fault test expected a changed alternative to fail the rule count, although only certificate evaluation detected it. Corrected versions were retained alongside the first attempts. The final fault tests reported 18 of 18 targeted cases, eight controls and three additional cases.

## Draft development history

- An early exploratory endpoint filter used the wrong sign on a projection difference when converting it to a pole order. The incorrect trials were discarded. The delivered graph computation uses only the ordinary and pair tests, the contacts, and the global identities of (17). The sign is checked by the two weight implementations. No exploratory endpoint filter is needed in Section 7.
- Several attempted orders of planes and stronger compatibility searches left the last class undecided. Conditioning on positive contact at infinity gave a smaller covering list. A four-plane prefix of the final sequence still allowed an endpoint contact, so its stronger zero claim was dropped. The six-plane sequence is rechecked directly.
- During the search for the alternative stationary certificate, a slow generic optimization run was stopped and a warm-start attempt repeated a branch until a recursion error. Resetting the solver between nodes avoided that search failure. The certificate uses integer arithmetic throughout verification.
- An early run of the second edge verifier reached the comparison step before the first verifier wrote stages.tsv. After the table was produced the same computation was rerun. A separate integration test in last.py passed a list to the alternate routine expecting a tuple. Converting the plane list to a tuple resolved the type error. All of its pair deletion traces were compared again.
- The storage service changed PDF bytes after typesetting. The read-back file was used in the archive. The clean build digest and the distribution digest have separate roles in results/pdf_check.json.

## Release checks

The received draft ZIP has SHA-256 65c001ae3be007a55749ffd0478b2ed8f48088531a210cbf11c583bf0a125a44. The matching draft PDF has SHA-256 5ad4c8d48de6caf4b95c0ca051a7bf17d5af8cf17840f081662a42728b2d670f. All 56 members and the 11 original imports were compared with their sources.

The first typesetting attempt stopped because the installation lacked a generated pdfLaTeX format. A local format and font map restored compilation. The first working format used fallback hyphenation and produced a different line break on page 21. Rebuilding with the English language configuration reproduced the original draft SHA-256 e3696a61d20c17588ab5fc636b3565df720813d64aa66d86456b79f1f53a6774 in both builds. Text and 100 dpi RGB pixels agreed with the draft PDF on every page.

The release builds have SHA-256 c802afbe528a532e951ef31ffde9036b09f0ed2ba0e6a7a7535ff83ce7ace40e. The distributed PDF has SHA-256 789d287ecc08a749ea3ba0e9b3b8f58169d1aa25d297d23da7a318a8e467ec51. The read-back file and both clean builds agree in extracted text and 100 dpi RGB pixels on all 21 pages. The two hashes serve different purposes in results/pdf_check.json.

A preliminary packaging check detected a literal Japanese draft label in the document checker itself. The test uses the equivalent Unicode escapes in the release. The proof text and the PDF were unaffected.

The enumeration, stationary certificates and finite matrix tests are exact calculations subject to the stated inputs. The arguments on coverage, fields, orders and proper intersections also require the proofs in the article and the cited results. The selected tests leave the feasibility of every retained word undecided.
