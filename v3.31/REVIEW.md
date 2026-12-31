# Review record and follow-up — GST v3.31 final version

14 December 2026 · DOI 10.5281/zenodo.25149701

## Record 45: supplied review summary

The author supplied a summary attributed to Claude, reporting no new findings. The original `literature_check_45.md` and its 51 check files were not supplied in this release session. The reported source-record size is 35,619 bytes and its reported SHA-256 is `9a0b96734383168564f47b077a43dba8dd4c23e7cf5b1bbed3f0aa9537595b35`; these are attributed identifiers, not a fresh verification of that original file.

The summary reports separate-model/code checks of all 64 background positions, all eight endpoint configurations and the one-isolated-event bound; complete consumption and reconstruction of all 12,645 certificate witnesses; and two matching-path calculations agreeing on 10,683 profiles, including path-zero constructions. It also reports review of all eight questions, 36 histories, 72 stored distance records, tables/figures and metadata, plus 14 expected mutation detections and two expected non-detections.

It explicitly did not execute the distributed certificate generator, the 72 v3.26 solver queries or the 23,328 classifier calls. Those were inspected as records. The finalization runs in VALIDATION.md execute them afresh. The claimed L:/G:/Drive placement and 52/52 matches belong to the supplied review summary; this release session does not independently assert remote-drive readback.

## Reference R1 and supplement 01

R1 concerns missing evidence for saved-package recomputation/readback, not a mathematical finding. This final package adds the fresh run, a saved-archive extraction/readback run, input hashes and measured resource usage. The receipt names the exact saved candidate and its checked inputs. Final sealing changes only receipts, validation text and the manifest; no numerical input changes after that run.

For supplement 01, check the final manifest and standalone/archive PDF identity; compare all code/data/example and numerical-result bytes with draft 01; inspect the readback input identities and rerun as desired. Distinguish the supplied review report, freshly executed checks and inherited results. Shared finite data and prior theorems remain dependencies; no external peer-review status is asserted.

## Original review questions (retained for traceability)

1. **Domain and forced background.** Check all maximal graded intervals below the 64 background sources. Does the 41-event requirement force exactly the nine listed record heights, with all maximizing intervals in the event-representable class and only eight endpoint configurations? Confirm that there is at most one isolated event in every configuration.
2. **Eight-mark normalization.** Verify order-convexity of central and boundary mark sets, their mutual incomparability, and the order-ideal claims for I and I union U. Confirm that all twenty palettes have two disjoint diamond orders and preserve categories. The lemma need not preserve paths or event orders.
3. **Eleven structural exclusions.** Check that no neutral events remain in `(a,40-a,a-1,1,1)`, that both singleton boundary counts require distinct isolated components, and that the two inequalities give exactly `15 <= a <= 25`. The proof must cover all backgrounds, not only the canonical construction.
4. **Complete positive coverage.** Read the entire 227,626-byte certificate without relying on the generator. Verify all component colorings, their sums, sorted unique coverage of precisely 12,645 nonexcluded profiles, and actual-history realizability. Confirm that the palette argument transfers the constructions to all twenty pairs.
5. **Matching-path criterion.** Check necessity for arbitrary matching paths and endpoint choices, and sufficiency with path zero on fixed intervals. Verify the 512-subset calculation giving 10,683 profiles and the difference of 1,962 realizable profiles that require a path change.
6. **Counting scope.** The counts are five-count profiles. Neither 12,645 nor 252,900 is a full-history count. A profile does not fix distance. The supplied changed-record sets are not claimed minimal; two examples can also be realized without changing background paths.
7. **Numerical checks.** Verify the 23,328 classifier calls on actual representative histories, 1,684 direct local diamond assignments, the three document tables/figures, the 36 explicit inputs and 72 comparisons with the final v3.26 solver. The 252,900 local-pair/profile combinations were not each separately run through the distance solver.
8. **Distribution and metadata.** Check full regeneration, source/inherited identities, the standalone and archived PDF, manifest and readback. Confirm three theorems, one lemma, three figures, two directly used references, and DOI 10.5281/zenodo.25149701.

Priority: items 1–5. `code/run.py --rebuild` is the principal entry point. Add `--solver /path/to/v326/code/distance.py` to rerun the earlier solver; without it, only stored distance results are audited. `code/realize.py` constructs an actual history or reports a specific exclusion status.

Final placement and readback are described in README.md. The author performs the Zenodo upload.
