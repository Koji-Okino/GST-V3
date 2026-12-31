# Final validation — GST v3.32

14 December 2026 · DOI 10.5281/zenodo.25149712

## Result and evidence scope

The complete final verification, both certificate reconstructions and saved-candidate recomputation passed. The supplied completion report of review record 46 has no mathematical findings. REVIEW.md separates that reported external review from the executions performed during finalization. The full external review files were not opened here. The computations share local finite inputs and inherited results; no fresh older-version distance-solver run or new independent scientific replication is claimed.

## Inputs and unchanged mathematical data

Both supplied draft attachments were read locally. All 44 draft manifest entries passed and the draft archive PDF equaled its standalone attachment. Exact input identities are in results/finalization.json. Twenty-eight numerical source, data and expected-result files remain byte-identical to draft 01, including both certificates, the profile CSV, the minimum-cost frontier log, all inherited support files and the verification report. The only code change renames the final zero-change example; its actual history and other result fields are identical.

The final v3.31 source identities and fourteen inherited-file digests remain in data/origin.json. Verification of that source archive's 47 entries is inherited provenance from draft preparation, not a new retrieval during finalization. All fourteen retained files are hashed again during each current run.

The new proof directly uses v3.31's event data, normalization, matching-path criterion, domain and eleven exclusions. Earlier global maximum-gap proofs remain inherited dependencies. The classifier's inherited distance values are not a separate verification target in this version.

## Executed final checks

| Check | Result |
| :--- | :--- |
| Maximum backgrounds | All 64 background sources; nine positive heights totaling 41; twelve maximizing intervals; eight configurations. |
| Canonical domination | Alternative event orders contain the canonical relations; record 3 has two versus five relations; records 17 and 18 have equal relations. |
| Local maps and palettes | Seven component types, 1,684 direct diamond maps and all twenty order/category checks passed. |
| Formal domain and minimum | 12,656 profiles; minimum zero for 10,683, one for 1,962, eleven impossible. |
| Location classification | All 17,658 decisions checked; exact classes 1,054 / 593 / 315 and all 3,500 positive decisions. |
| Alternate endpoint | All 1,962 record-3 requests at lower endpoint 260 rejected. |
| Location certificate | All 49,016 bytes consumed; unique complete positive-key coverage, option indices, masks, capacities and sums passed. |
| Minimum certificate | All 290,851 bytes consumed; complete coverage of 12,645 realizable profiles and minimum-cost contribution checks passed. |
| Actual histories | 10,683 matching inputs plus 3,500 location witnesses: 14,183 classifier calls, with exact changed-record sets checked. |
| Examples | All 28 rebuilt, covering twenty retained local pairs and every allowed record for the three representative profiles. |
| Regeneration | Both certificates, the complete CSV and all nine frontier sizes reproduced byte for byte; final frontier 1,368,958. |
| Constructor statuses | Feasible, unavailable sole-change location, matching, impossible, outside counts, negative counts and outside pair statuses checked. |
| Documents | Both language tables, thirteen chart bars, two theorems, two lemmas, three figures, title, DOI and sole direct reference passed. |

The numerical command is:

```sh
python3 -B code/run.py --rebuild --metrics /outside/package/metrics.json
```

The first run wrote to results/rebuild_metrics.json. The saved-candidate run writes outside its extraction. Logs are results/rebuild.log and results/readback_run.log; both end with `PASS all GST v3.32 checks` and their exact equality is checked in the readback receipt.

## Execution and resources

Environment: Linux, Python 3.12.16, 14.2.0 (g++). Numerical Python dependencies are standard-library only. Assertions remain enabled. Every numerical process and its children inherit the 27,500,000,000-byte address-space ceiling.

| Run | Elapsed seconds | Peak parent RSS, bytes | Peak child RSS, bytes |
| :--- | ---: | ---: | ---: |
| Final verification and regeneration | 16.882 | 95,440,896 | 422,821,888 |
| Saved-candidate recomputation | 17.514 | 95,338,496 | 422,821,888 |

RSS entries are individual-process maxima, not a sum of simultaneous processes. Runtime varies by machine and load.

## Saved candidate and final seal

The English PDF was saved and retrieved. All eight pages have identical text and rendered pixels before and after delivery metadata was added. The retrieved bytes are used in both the archive and standalone delivery.

A candidate archive was closed, reopened and freshly extracted, with ZIP CRC and every manifest entry checked before the full regeneration command ran from that extraction. All extracted members were hashed again after execution to check that the run changed none of them.

results/readback.json identifies the saved candidate, its immutable checked inputs, command, output hash and run times. Final sealing adds the three readback receipts and updates only this validation report and the manifest. All listed code, data, examples, expected results, manuscript and PDF retain exactly the recomputed bytes. The receipt does not assert a self-referential hash for its enclosing final ZIP. The final ZIP is separately reopened and every manifest entry and standalone/archive PDF identity checked.

L: and G: placement and final-copy readbacks remain user-side steps. Neither drive was accessed in this session.

## PDF and distribution

The English paper has eight pages, 205,791 saved bytes and SHA-256 `43ffccbe81edd8af3d86a505bfbbfa68efcea5b5a3a2dd77f86b2d422e1f252e`. All pages were rendered and visually inspected. The final TeX build has no warnings or overfull/underfull boxes, all text blocks lie inside page bounds, and all fonts are embedded with Unicode mappings. The ORCID, current DOI and sole direct-reference DOI links are present. Details are in results/pdf_check.json.

Installed TeX source files were compiled with a locally prepared format and font map. This is a build-environment setup; the distributed source uses ordinary TeX Live packages as listed in README.md.

The final English paper contains no product name. PROOF_ja.md is the only Japanese-language document; no Japanese PDF is included. Both deliverables are below 400 MB. SHA256SUMS.txt covers every other archive member. The author performs the Zenodo upload.

## Scope retained

The optimum concerns five aggregate counts, not preserving an existing history, full cut assignment or distance. Record 3 is forced for 1,054 profiles only among one-change realizations. The positive-height scope of Lemma 1 is now explicit; height-zero records remain fixed. Neither all changed-record sets of size at least two nor all possible local path pairs are classified.

Counts of 1,962 and 3,500 refer to profiles and profile/location pairs, respectively, not complete histories. The distributed verifier checks full location witnesses on one representative retained pair and all twenty palettes, with 28 explicit examples. The supplied external review reports a wider 70,000-witness reconstruction; that scope is attributed to the reviewer, not to the distributed verifier's current run.

The saved candidate had 42 manifest entries; all passed. All 41 immutable checked inputs match the final package.
