# Drafting-side validation — GST v3.33 final version

14 December 2026 · DOI 10.5281/zenodo.25149730

## Status and scope

The final package retains the mathematical content and exact numerical results of draft 01. The author-supplied record-47 report lists no new findings. It is a drafting-side review, not external scientific replication; its scope and unexecuted items are summarized in REVIEW.md. The finalization checks execute the distributed Python and C++ implementations, regenerate the certificate and expected tables, recompute from a freshly extracted saved candidate, and inspect all eight PDF pages.

The two algorithms share inherited finite graph data and mathematical dependencies. Their agreement is not described as external scientific replication. No fresh older-version distance-solver execution is claimed.

## Source identities

The final v3.32 archive has SHA-256 `ab6b9815af9a40150935780cdde5cc4f9a4213a6e94a49fab9aeadf0fee86ccd` and its standalone PDF has SHA-256 `43ffccbe81edd8af3d86a505bfbbfa68efcea5b5a3a2dd77f86b2d422e1f252e`. All 45 source manifest entries and standalone/archive PDF identity passed before preparation. Fifteen inherited code/data files retain their exact bytes; their current and source paths are recorded in data/origin.json and their hashes are checked in every full run.

The direct dependency supplies the 1,962-profile target class, matching criterion, canonical background reduction, lower-endpoint restriction and finite event/rule data. The newly computed path-pair information is not read from that source.

## Executed checks

| Check | Result |
| :--- | :--- |
| Shared domain | 12,656 source profiles; exactly 1,962 have minimum one. Matching and impossible profiles are excluded from the new target. |
| Coordinate compression | All twenty supports checked; monotone coordinate maps preserve five categories, and the strict lift is a section on all eighteen points. |
| Local exhaustive enumeration | 104,976 raw eighteen-point assignments; 7,056 preserve the event order; 76 distinct contributions and 1,556 pair/contribution incidences. |
| Original-support enumeration | All twenty original supports of sizes 21,27,33,39; total 1,775,298 order-preserving assignments; every pair-specific contribution set agrees. |
| Exact path-pair decisions | All 125,568 profile/pair tests, including diagonals; only masks 6168,12935233536,12935239704, with counts 558,480,924. |
| Separate global computation | Eight zero-cost convolution stages; final height 37 has 699,136 residuals; every profile mask agrees with the subset-sum computation. |
| Certificate | All 161,632 bytes consumed; 11,544 sorted unique keys exactly equal all positive decisions; local options, masks, capacities and sums checked. |
| Actual histories | Every positive witness reconstructed on all twenty retained pairs: 230,880 classifier calls; exact counts, requested paths and changed-record set {3} checked. |
| Other background paths | Path zero on both sides for every other background record in every constructed witness. |
| Local graph | Eight paths, nine fixed edges, no active variable rows; all edges are two-step diamonds; all-pairs BFS distances equal inversion counts. |
| Universal pairs and menus | Exactly four universal unordered pairs, no universal ordered pair, sixteen minimum two-entry menus; every profile has minimum local distance three. |
| Examples and statuses | Thirty examples rebuilt; feasible/forbidden directions, matching/impossible profiles, invalid counts and outside path/retained indices checked. |
| Regeneration | Exact local JSON, profile CSV, complete binary certificate, examples and verification results regenerated; separate-program outputs compared with saved values. |
| Documents | Both language profile tables, all 64 local cardinalities, two theorems, two lemmas, two figures, DOI, title and sole direct reference checked. |

## Reproduction and resources

The recorded command is:

```sh
python3 -B code/run.py --rebuild --metrics /outside/package/metrics.json
```

The actual metrics destination is outside the freshly extracted candidate. Every numerical process and its children inherit the 27,500,000,000-byte address-space ceiling. Assertions stay enabled. Python numerical dependencies are standard-library only.

| Run | Elapsed seconds | Peak parent RSS, bytes | Peak child RSS, bytes |
| :--- | ---: | ---: | ---: |
| Saved-candidate full verification and regeneration | 222.175 | 57,913,344 | 138,821,632 |

The metrics contain the Python version. RSS values are individual-process maxima, not a sum of simultaneous processes. Runtime varies by environment. Every numerical process and child inherits the 27,500,000,000-byte address-space limit.

## Saved-candidate recomputation

The final English PDF is saved and retrieved before it is put in the candidate archive. The saved PDF is compared to the generated PDF by extracted text and rendered pixels on all eight pages. The retrieved bytes are used in the archive.

The candidate archive is written, closed, reopened and freshly extracted. Its CRC, every manifest entry and standalone/archive PDF equality are checked before the full verification/regeneration command is executed from that extraction. Every member is hashed before and after the run. The receipt names the saved candidate, portable command, relative working directory, log hash and exact immutable tested inputs.

Final sealing adds results/readback.json, readback_run.log and readback_metrics.json and updates only this report and the manifest. Every listed code, data, expected result, example, review document, manuscript and PDF retains the recomputed bytes. No self-referential hash of the enclosing final ZIP is asserted. The sealed ZIP is reopened and all final manifest entries and PDF identity are checked.

Final delivery bytes are retrieved once more and their identities checked. Final L: and G: placement remain user-side steps; neither drive is accessed here.

## PDF and distribution

The final English PDF has eight pages. Its exact size, SHA-256 digest, source identity, font report and metadata/text/pixel comparison are recorded in results/pdf_check.json. All eight pages are rendered and visually inspected. The ORCID, own DOI and sole reference DOI links are checked.

The build uses installed TeX files with a locally prepared format and font map. The distributed source uses ordinary TeX Live packages listed in README.md. The paper and registration description contain no product name. PROOF_ja.md is the only Japanese-language document; no Japanese PDF is included. Both deliverables are below 400 MB. The author performs the Zenodo upload.

## Limits retained

The path-pair classification restricts the sole changed background record to position 3. It does not optimize other sole-change locations or larger changed-record sets. The five aggregate counts are fixed, but previous histories, complete cuts and global distance are not. The local distance three is a distance in the isolated record-3 path graph, not a full-history distance. The 11,544 count refers to profile/ordered-pair incidences, not all histories; the 230,880 count is those witnesses reconstructed on twenty retained pairs.


The final saved-candidate run passed with Python 3.12.16 and g++ (Debian 14.2.0-19) 14.2.0. All 41 candidate manifest entries matched; all 42 extracted members remained unchanged. The 40 immutable tested inputs remain identical after sealing. The run log ends with `PASS all GST v3.33 checks`.
