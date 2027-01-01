# Review record 33 and response · GST v3.19

Final version · 13 December 2026 · DOI 10.5281/zenodo.25124126

## Review scope

The review concerned research draft 01. Its report, `literature_check_33.md` (39,214 bytes, SHA-256 `b139afb8a89d94fbcfbb94560c8ce1997ed4f5fbbd795ec3d70093b0ea9cc12e`), was read during finalization. The report and its 51 supporting files remain in the author's review directories. The report records no mathematical counterexample, proof gap, computational discrepancy or presentation issue in the draft archive.

P1 concerns a single apostrophe in a separately circulated registration message. The description in `ZENODO.md` retains the ASCII apostrophe in `record's`. All registration fields from the draft archive are unchanged.

## What the reviewer checked

The reviewer used a separate set of programs and previously prepared finite tables. The entries below summarize that report. They identify which conclusions used calculations and which relied on reading the arguments or code.

| Item | Evidence reported |
|---|---|
| 1. Coordinates | Subset tests for 630 sets and three sources. Direct enumeration on 7,840 unordered profiles confirmed the same saturated steps as the local orders. |
| 2. Local orders | All 563 entries and 1,134 cover-edge incidences agreed. The cap census came from the preceding review. Its completeness is an inherited premise. |
| 3. Shuffles | Two polynomial computations agreed with every reported coefficient. Direct path counts on the 7,840 states agreed in both modes. |
| 4. Overlap | A restricted example with 20,972 starts confirmed both decompositions. Exactly 968,303,800 strict histories in that example entered the intersection after starting in II outside I. |
| 5. Extremes | Both joint distributions and all twenty maximizers with one endpoint were checked. Each has distance 12 and height 39. |
| 6. Fixed endpoints | The reviewer rebuilt the fourteen-set interval and checked labels and saturated paths. Both new initial covers gave residual hitting size 17 and the 204 known obstructions. The unrestricted conclusion uses downward closure. |
| 7. Width | Nine inherited examples and the cell deadlines were checked. The general argument was read using the inherited unique decomposition. |
| 8. Indexing and delivery | A separate implementation checked all seven example indices. The reviewer checked the manifest, references and draft PDF text. The supplied programs and their logs were read, with no execution of those programs by the reviewer. |

The reviewer recorded corrections to three review utilities and retained their earlier runs separately. They concern the review process only. Those utilities were not rerun during finalization.

## Changes and checks during finalization

- The English paper and Japanese proof now specify the state order, coordinate numbers and the source-to-cap map. Both explain the first-step counts in Section 7. The English text also gives the 66-digit saturated total in scientific notation. The theorems, numerical results and scope are unchanged.
- All 155 inherited files were compared with the original v3.18 ZIP. The 173 files consisting of those inputs, six research programs, four data files, seven examples and the main run script are byte-identical to research draft 01.
- The additional standalone check `validation/check_tables.py` was added after the review. It uses the published finite inputs without importing the research programs. It tests the new table, all history coefficients, both joint distributions, the twenty maximizers, and the split into one, six and three paths according to the first step. The draft review predates these editorial additions and both new validation scripts.
- `validation/check_indices.py` reuses the distributed selector and verifier. It checked all seven examples, 12-step and 39-step paths for each of the twenty one-endpoint maximizers, and 984 additional rank tests at class boundaries and sampled indices. These tests are separate from the default 972 round trips. See `results/final_indices.log`.
- `results/final_replay.*` records the fresh default run. `results/replay_full.*` records the separate full run, which starts by repeating the default computations. Each JSON record specifies the command, exit status, wall time and peak child-process resident memory. The files `results/replay.*` and `results/pdf_check.json` describe the draft.
- Both final runs exited successfully. The default log matches the draft default log. The full log is byte-identical to the default log followed by the v3.17 full log preserved in the v3.18 release. The latter portion includes the 128 cover checks, the older proof checks, and 65,053,380 recoveries across all four ring and storage-time combinations.
- All eleven pages were rendered and visually checked. Both printed commands were extracted and executed. `results/final_pdf_check.json` records the saved PDF checks. The DOI strings were checked against the supplied registration data. Online DOI resolution was not tested.

The review and finalization checks share the finite premises. Independent scientific verification remains open. The 822,085,189,632,000 profiles and their histories were counted by exact products. No unrestricted population census, enumeration of all widths, stochastic model or count of labelled trajectories is claimed.

## Original review questions for research draft 01

1. **Operation and coordinates.** One step changes exactly one record to a realizable proper violation subset. Check fixed coordinate recovery from unordered profiles throughout a history, closure of each ideal and the equivalence of local and global saturation. Labels and same-violation relabellings are not counted.
2. **Local completeness and graph extraction.** Use the final v3.18 census, including the complete source-III cap. Check all 563 cap entries, 538 distinct cap sets, 593 sets in the region, and the 630-entry computational dictionary with 37 unused reduced entries. Verify all strict inclusions and transitive reductions, the 1,134 cap-incidence cover edges and their one-through-six-cell deletion sizes. The inherited completeness theorem is a premise; explicit witnesses alone do not prove it.
3. **History polynomials.** Verify the terminal base case and first-step recurrence, the shuffle coefficient and the absence of a factorial division for unordered records. Check every coefficient for sources I, II, III, the intersection and the full initial ideals in both strict and saturated modes. Source ranges are 12--58/11--53/10--50 and 33--58/29--53/27--50.
4. **All-start union.** Check that intersection subtraction is by the initial profile, while the positive II-outside-I class restricts only its initial Q4-second set. Descendants may enter the intersection. Check both exact total integers, positive coefficients at every length 0--58 and the common zero-step coefficient 1,843,200.
5. **Distance and unique endpoints.** Verify the general formula for shortest length and count, interval support of strict lengths, unique height-58 profile, degree-one maximum 39 and exactly twenty maximizers with twelve nonminimal records. Check the full 407-pair distance-height distribution and the two explicit histories of the same degree-one profile.
6. **Non-graded interval.** This is the main structural result beyond the bounded counts. Check all fourteen realizable sets between the stated B and T=V48, every cover relation, and the polynomial x^3+9x^4. Verify the same initial and final whole-cover profiles, saturation in the unrestricted realizable order, and the direct residual hitting checks (17 and 204).
7. **Width and scope.** Verify the profile-order isomorphism at all fixed widths at least seven using the unique 65+1 decomposition. No labelled-trajectory multiplier is asserted. The numerical height bounds are restricted to the three ideals; unrestricted cover counts, history totals and heights remain unresolved.
8. **Indexing and delivery.** Check length-conditioned indices, suffix and local recurrences, shuffle-subset ordering, inverse ranking after reordering initial records, and invalid requests. The implementation reports 972 round trips across 324 classes, direct labels for 324 histories, seven saved examples and two direct cover checks. Verify the inherited 155 files, all four references, the English/Japanese agreement, manifest and standalone/embedded PDF equality.
