# Drafting-side validation — GST v3.35 final

14 December 2026 · DOI 10.5281/zenodo.25149756

## Inputs and scope

All 50 manifest entries of the supplied draft 01 match. Its standalone English PDF is byte-identical to the archived PDF. The 21 inherited files remain unchanged and are checked by the reproduction command. The mathematical text, numerical algorithms and supplied data retain the draft results. FINALIZATION.md identifies the editorial changes and distinguishes the user-supplied Claude comparison summary from work executed in this session. The final-version supplement 01 is pending.

Both numerical implementations use the same inherited finite model. Their agreement is drafting-side verification, not external scientific replication. The palette enumeration checks the finite representative construction; completeness for arbitrary admitted cuts relies on Lemma 1's convex-color and neutral-placement proof. Scenario counts are capacity-certificate counts, not full-history counts.

## Reproduction scope

| Check | Coverage |
| :--- | :--- |
| Admitted endpoints | Eight configurations and twelve distinct local intervals; alternative relations dominate canonical ones. |
| Exact local rule graphs | 1,887 paths and 5,308 undirected edges; no active variable rule; all edges are adjacent incomparable swaps. |
| Local cost formula | All 1,226 endpoint/contribution rows have constructed local paths attaining the claimed cost. |
| Separate local enumeration | C++ directly enumerates 25,424 valid eight-point assignments and compares every local row and cost. |
| Low-cost scenarios | All 69 nonempty scenarios and 432 distinct summed contributions. |
| Complete integer counts | 135,378 values; 68 rows zero throughout and only record 3 at cost three positive on all 1,962 profiles. |
| Capacity route | Python polynomial multiplication and C++ direct labeled assignment enumeration. |
| Optimal path pairs | 7,848 decisions, exactly 5,772 positives. |
| Witness file | All 80,824 bytes, sorted unique keys, exact positive-set coverage and 2,886 inherited fixed-direction rows. |
| Core optimal histories | 5,772 witnesses x 20 retained pairs x 4 endpoint choices = 461,760. |
| Core matching histories | 10,683 profiles on the representative retained pair and canonical endpoints. |
| Total core histories | 472,443 inputs; fifteen saved request/result examples checked separately. |
| Regeneration | Local specifications/tables, scenarios, exact counts, optimal certificate, classifications, summary and examples compared byte for byte. |

## Saved-candidate execution

The final candidate is closed, reopened, CRC-checked and extracted to a fresh directory before execution. The command is:

```sh
python3 -B code/run.py --rebuild --metrics ../metrics335_final.json
```

All finite-proof checks, all 472,443 core history inputs, fifteen saved examples, complete byte-for-byte regeneration and the separate C++ reconstruction passed. The log ends with `PASS all GST v3.35 checks`. All 48 candidate manifest entries matched; all 49 extracted files remained unchanged after execution.

| Measurement | Final saved-candidate run |
| :--- | ---: |
| Elapsed seconds | 729.397 |
| Peak parent RSS, bytes | 37,371,904 |
| Peak child RSS, bytes | 156,278,784 |
| Address-space limit, bytes | 27,500,000,000 |

The RSS values are individual-process maxima, not simultaneous sums. Python 3.12.16 and g++ (Debian 14.2.0-19) 14.2.0 were used. Assertions remained enabled, and child processes inherited the address-space limit.

Final sealing adds three readback receipts and updates only this report and SHA256SUMS.txt. All 47 other tested files retain the exact tested bytes. The final ZIP is reopened and every manifest entry and standalone/archive PDF identity checked. The enclosing ZIP hash is not stored inside itself.

## English PDF

The final English PDF has seven pages and sixteen embedded fonts with Unicode mappings. All seven pages were rendered and visually inspected, including a close view of the corrected inline options. All four options, `--endpoints`, `--retained-pair`, `--out` and `--rebuild`, extract with two ASCII hyphens. There are no TeX warnings, overfull/underfull boxes or off-page text blocks. The DOI and ORCID links are correct.

The saved/retrieved PDF has identical extracted text and rendered pixels to the generated PDF on all seven pages. Its exact bytes are used inside the ZIP. The local TeX setup used installed TeX files with a locally prepared format and font map. Measured PDF identities and font details are in results/pdf_check.json.

## Distribution and limitations

The English manuscript and Zenodo description contain no AI product names. PROOF_ja.md is the only Japanese-language document; no Japanese PDF is included. The sole direct reference is GST v3.34. Deliverables are below 400 MB. L: and G: were not accessed here. The author performs the Zenodo upload.

The objective is the sum of background local distances, excluding the retained record and inter-record exchanges. It is not the full interleaved-history distance. Endpoints, paths and interleavings may vary subject to the profile and retained pair. No supplied history or complete cut assignment is preserved. Higher-cost solutions and optimization after forbidding record 3 are not classified. The older global-distance solver was not rerun. The comparison summary's separately reported computations are not added to this release's 472,443 core history inputs.
