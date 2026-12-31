# GST v3.38 - Finalization record

15 December 2026 - DOI 10.5281/zenodo.25155746

## Source and changes

The research draft 01 archive has SHA-256 `5edc2bef2aadc9e2356fec7e06baf3a7994aaf7a6d2a5b526c7a404ba1e0d55b`. Its 37-entry manifest passed. The final GST v3.37 archive was also retrieved: its hash matches data/origin.json, and all 14 inherited file hashes match the actual source archive.

The theorem statements, proofs, numerical source, data, expected tables, standard reversal example and Zenodo registration text are unchanged. The manuscript header is marked final; its last sentence about pending comparison is replaced by a statement about the scope of the computations. PROOF_ja.md and the release documents update the comparison status. The English PDF is rebuilt.

The newly bundled repro/numerical_inputs.zip contains the 26 numerical files used in the draft, unchanged byte for byte. It is not the unavailable historical snapshot with SHA-256 d1b65d1515f2ff185bc36936d3f90ba5fee0ffba236ee15e5f5d3c8632e587b6. The new snapshot hash and individual file hashes are in results/execution.json.

## Received comparison summary

The user supplied the text summary of comparison record 52. The original literature_check_52.md and checks52 artifacts were not retrieved here. The summary reports zero findings and no additional references, and describes the comparison as drafting-side work rather than independent validation. Its reported record hash is `b68d79ee849cd23a46eb3ad9d44ccc3957dcbbf7b0c85cfabbaf112b2d92c3ab`; this is a received identifier, not a digest independently verified in this session.

The summary reports agreement for local BFS distances on 2,313,053 ordered pairs; eleven local spaces and their descent/connectivity properties; the region and intersection tables; the 57 ceiling rows; direct tuple-graph enumeration through ceiling 23; the reversal lower bounds; 54,432 constructed walks; 1,161,648 distinct essential vertices; and 40,800 reconstructed complete history pairs. It also reports detection of 16 deliberately faulty cases. These are attributed reports, not additional executions of those checking programs here.

Two first-version expectations in the comparison programs were corrected: endpoint transport at record 17 uses event sequences rather than identical path indices, and a move may leave a nonzero sign unchanged. The summary identifies these as corrections to the comparison programs, not defects in the distributed manuscript or code.

The comparison had not executed the distributed programs or rebuilt the PDF, directly enumerated the tuple graph above ceiling 23, received the historical numerical-input ZIP, or recreated the seven-page pixel-comparison record. The current finalization executes the distributed verifier, rebuilds and inspects the PDF, supplies a new numerical-input snapshot, and checks saved-file rendering and integrity. It does not claim direct enumeration of the entire tuple graph, verification of the unavailable comparison artifacts, or independent validation.

## Handoff

Only the English PDF and the distribution ZIP are standalone deliverables. PROOF_ja.md is the sole Japanese document, and no Japanese PDF is included. Copy the final deliverables to the local V3/v3.38 directory and to G:/My Drive/AI/V3/v3.38, then compare SHA-256 values after reading them back. The user uploads the release to Zenodo. The final release remains available for the follow-up comparison of its packaging.
