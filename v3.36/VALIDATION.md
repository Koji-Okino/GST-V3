# GST v3.36 — Verification report

15 December 2026 · DOI 10.5281/zenodo.25155695

## What was checked

The source archive contained 57 entries. All 56 entries in its SHA-256 manifest passed, and its English PDF matched the separate source PDF. The 26 inherited files identified in data/origin_v335.json were checked against their hashes. The direct dependency is GST v3.35, DOI 10.5281/zenodo.25149756. The earlier global-distance calculation and the complete v3.35 history sweep are outside this run.

| Check | Result |
| --- | --- |
| Matching class | The complement of 1,045 + 7 + 920 + 1 exclusions has 10,683 profiles. The ordered decision, previous predicate, capacity count and subset-sum witness test agree on all 12,656 profiles. |
| Local rewrite graphs | 12 intervals, 1,887 local paths and 5,308 undirected edges. All edges are adjacent incomparable swaps. |
| Palette enumeration | 25,424 valid assignments and 1,226 interval/contribution rows. |
| Restricted values | 10,683 at zero, 1 at five, 314 at ten, 593 at twelve, 13 at twenty-two and 1,052 infeasible. All optimal sets of changed records agree. |
| Previous positive-cost class | 908 profiles still admit one changed record, 13 require two and 1,041 become infeasible. The 11 previously infeasible profiles remain infeasible. |
| One changed record | None of the 13 profiles admits a one-record realization under the restriction. All 13 × 8 tests over the other positive-height records fail to find one, with no cost cutoff. |
| Exceptional profile | 145 nonempty scenarios and 1,807 contribution sums after deduplication within each scenario. Two counts are positive, each 12. |
| Full min-plus recurrence | 1,318,424 final states, with no cutoff on cost or number of changed records. |
| Binary certificate | 922 sorted unique keys and 14,768 bytes. The support counts are 594 for {7}, 315 for {17} and 13 for {7,17}. The two choices at the exceptional profile account for the extra key. |
| Positive-cost reconstruction | 922 witnesses × 20 retained pairs × 8 endpoint configurations = 147,520 checks. |
| Matching reconstruction | 10,683 checks on one retained pair and canonical endpoints. Section 5 explains the transfer. |
| Total | 158,203 actual history-pair checks, plus 16 saved examples checked separately. |

The numerical tables, witnesses and examples were regenerated and compared byte for byte. The local options, local graphs, classification, thirteen-profile list, block sizes, exceptional scenarios, certificate, examples, stage counts and C++ summary retain their original bytes. The revised summary includes the disjoint partition for the last row of Theorem 1.

## Saved-input run

The input ZIP was closed, reopened, CRC-tested and unpacked in a fresh directory. Its SHA-256 manifest covered 53 files. All 54 extracted members, including that manifest, were identical before and after the following command.

```sh
python3 -B code/run.py --rebuild --metrics ../metrics336.json
```

The command exited successfully. The final line of results/readback_run.log is `PASS all GST v3.36 checks`. The C++ calculation derives its local options from data/posets.txt. It enumerates the labeled capacities directly and reconstructs the entire cost and support table without reading the Python decision rule or option table. Both methods use the same inherited finite model.

| Measurement | Saved-input run |
| --- | ---: |
| Elapsed seconds | 284.504 |
| Peak parent RSS in bytes | 57,905,152 |
| Peak child RSS in bytes | 1,326,731,264 |
| Address-space limit in bytes | 27,500,000,000 |

The RSS maxima are per-process measurements. Python 3.12.16 and g++ 14.2.0 were used with assertions enabled. The child processes inherited the address-space limit.

The final archive adds the log, metrics and readback record. This report and the manifest are then finalized. The 52 fixed files listed in results/readback.json retain exactly the tested bytes, including the delivered PDF, its source, the proof, the code, the data and the generated mathematical outputs. SHA256SUMS.txt covers every other member in the final archive. The candidate digest in the readback record identifies the earlier saved input to the run.

## PDF and scope

The final English PDF was checked on all seven pages. All 15 fonts are embedded with Unicode mappings. The second TeX pass has no warnings or overfull or underfull boxes. Page contents, dates, title, DOI, ORCID, reference link, page bounds and command-line hyphens were checked. The retrieved standalone PDF agrees with the local build in extracted text and rendered pixels on every page. Its exact bytes are included in the archive. The PDF checks are recorded in results/pdf_check.json.

The common record-3 path is freely chosen. The objective excludes the retained record and exchanges between distinct records. It does not impose preservation of any given paths or interleavings. The classification covers all optimal changed-record sets. It leaves the number of complete optimal histories undetermined.
