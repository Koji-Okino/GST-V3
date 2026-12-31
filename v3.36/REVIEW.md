# GST v3.36 — Proof checks and revision record

15 December 2026 · DOI 10.5281/zenodo.25155695

## The final row of Theorem 1

The final row needs a set equality. Counting matching profiles alone cannot identify the complement of the earlier rows. Sections 1 and 2 now prove the equality explicitly. The Japanese proof gives the same argument in Section 2.

Let U consist of the profiles with a saturated boundary of size 1, 3 or 5, together with s = (21,14,14,5,7). Let M denote all profiles admitting matching local paths on every background record. Matching forces each saturated boundary to be a sum of whole record heights. The available heights cannot sum to 1, 3 or 5. For s, the saturated A rectangle leaves B with heights 7, 9 and even heights totaling 4. No subset has the required boundary capacity 5 or 6. Thus U and M are disjoint.

In the formal domain, the disjoint counts for U are 1,045 + 7 + 920 + 1 = 1,973. GST v3.35 gives |M| = 10,683. These counts exhaust all 12,656 profiles, proving the final row. The argument also excludes the all-zero scenario in Section 4 without assuming the cost-five result.

## Executable checks

- The function matching_complement in code/verify.py checks the disjoint partition on every formal input. It compares the complement with positivity of the four-group capacity count, existence of a subset-sum witness, the prior matching predicate and the zero-cost decision.
- The independent C++ program enumerates the eight-point palette directly from data/posets.txt. It propagates all optimal sets, including ties, without a cost bound. It uses the same mathematical model as the Python verifier.
- The one-change test addresses feasibility at any cost on the thirteen profiles. For each profile the verifier tests all eight positive-height background records other than record 3. Zero-height records cannot change. The argument in Section 3 also covers both choices at record 17 and record 18.
- The exceptional counts describe labeled residual capacity assignments paired with distinct contribution sums. There are two positive scenarios, each with count twelve. These counts do not enumerate histories.
- The constructive sweep tests 922 profile/support keys at every retained pair and endpoint configuration. The 10,683 zero-cost checks use one representative configuration. The transfer argument applies to all eight.

## What changed

The classification, local option tables, exceptional counts, thirteen-profile list, binary certificate and sixteen examples retain their original bytes. The summary adds the disjoint matching partition. The manuscript, proof, metadata and validation reports describe the final version. The proof classifies all optimal changed-record sets and leaves the enumeration of all optimal paths outside its scope.
