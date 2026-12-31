# Release validation — GST v3.31 final version

14 December 2026 · DOI 10.5281/zenodo.25149701

## Result and review scope

The finalization and saved-package readback both passed. The mathematical statements, numerical code, finite input data, existence certificate, examples and expected numerical results are unchanged from research draft 01. Final-version labels, review-status text and validation/delivery records were updated. Exact unchanged-file identities are in results/release_changes.json.

The user supplied a summary of Claude review record 45 reporting no new findings. The original record and its 51 check files were not read in this finalization session. REVIEW.md attributes the reported checks, original-record digest and L:/G:/Drive claims explicitly. The distributed generator, 23,328 classifier calls and 72 earlier-solver queries were not executed in that reported review; they were freshly executed here. This is a finite computational validation with shared data and prior theorems, not a claim of external peer review or a re-proof of all earlier results.

## Fresh source checks

- Attached draft ZIP: SHA-256 `674e5f2c1fd8c2d606e8cfa19e0cbed176b9778cec35d0fb6f5f384206fe6625`; all 40 manifest entries passed, and its PDF equaled the attached standalone draft PDF.
- Retrieved final v3.26 ZIP: SHA-256 `d63f118e659fd3a51c6d0f6ec60bf6c26a8b3be3df44a2b0defcf1949b6bb681`; all 45 manifest entries passed. Its original code/data directories were used read-only by the 72-query comparison.
- All eleven inherited file digests in data/origin.json passed. The final v3.30 archive itself was not retrieved again; its source-archive identity is inherited provenance rather than a new archive readback in this session.

## Executed numerical checks

Both recorded runs executed the following entry point with Python 3.12.16 and g++ 14.2.0 on Linux:

```sh
python3 -B code/run.py --rebuild \
  --solver /path/to/v326/code/distance.py \
  --metrics /outside/package/metrics.json
```

For the first run the metrics destination was results/release_metrics.json; the fresh-extraction run used an external path so that its extracted package stayed unchanged.

| Check | Result in each run |
| :--- | :--- |
| Complete maximum background | All 64 background sources; nine positive record heights totaling 41; eight endpoint configurations; at most one isolated event. |
| Local normalization | Thirteen components, seven poset types, 1,684 direct diamond assignments and all twenty eight-mark palettes passed. |
| Formal domain | All 1,370,754 six-category tuples enumerated; exactly 12,656 formal profiles. |
| Certificate | All 12,645 witnesses consumed and checked; exactly the eleven structural exclusions absent. |
| Actual histories | 12,645 general and 10,683 matching-path histories reconstructed and passed through the inherited classifier: 23,328 calls. |
| Matching paths | The 512 record subsets and their sums give 10,683 accepted profiles; 1,962 other realizable profiles require a path change. |
| Samples and stored results | All 36 histories, 72 stored distance records and the aggregate CSV matched. |
| Regeneration | All 227,626 certificate bytes and all thirteen frontier counts reproduced exactly. |
| Earlier solver | 72 fresh v3.26 queries, covering all twenty local pairs; distances and inversion counts matched, with gaps 41 and 43. |
| Documents | English/Japanese count tables, thirteen chart bars, three theorems, one lemma, three figures, title and the two direct references passed. |

The two execution logs are results/release_run.log and results/readback_run.log. They have identical bytes; both end with `PASS all GST v3.31 checks`. The metrics are separate measured records, not estimates.

| Execution | Elapsed seconds | Peak parent RSS, bytes | Peak child RSS, bytes |
| :--- | ---: | ---: | ---: |
| Fresh release run | 48.793 | 28,258,304 | 155,701,248 |
| Saved-package readback | 48.868 | 28,557,312 | 155,701,248 |

Every numerical process and its children inherited the 27,500,000,000-byte address-space ceiling. Reported RSS values are individual process maxima, not the sum of simultaneous processes. Assertions remained enabled. Runtime depends on environment and load.

## Saved-package readback: reference R1

R1 concerned a missing execution record, not a new mathematical finding. The following explicit record addresses it:

1. The English PDF was saved and retrieved. All ten pages retained identical extracted text and rendered pixels after delivery metadata was added. These retrieved bytes are used in the archive.
2. A candidate archive was written, closed, reopened and freshly extracted. Its ZIP CRC check and all 44 manifest entries passed. Every extracted member matched its saved source, and its PDF matched the retrieved standalone PDF.
3. The full numerical command above was executed from that fresh extraction, including regeneration and the external solver. All extracted files were hashed again afterwards and remained unchanged. The full log and resource measurements are included.
4. results/readback.json identifies the exact saved candidate archive and 43 checked files by SHA-256. Final sealing adds the three readback receipts and replaces this validation report and the manifest only. Every listed input, including all numerical code/data/results, paper.tex and the PDF, remains byte-identical. No self-referential hash of the enclosing final ZIP is claimed.

The final ZIP manifest lists every other member; all entries and the standalone/archive PDF identity are checked again after sealing. The L: and G: copies are user-side placement steps, not accesses performed in this session.

## English PDF

The final PDF has 10 pages, 212,077 bytes, SHA-256 `bb9382312a2e31d2cf63bc001779febd5b1e21d99b4a304bfbf7aa86d1f8d40e`. All pages were rendered and visually inspected. Fonts are embedded with Unicode mappings; all four expected external links are present. The final TeX build has no warnings, overfull/underfull boxes or extracted text outside page boundaries. The title, three theorems, one lemma, three figures and two direct references are retained. Installed TeX files were used with a locally prepared format and font map. Details and the generated-versus-delivered hashes are in results/pdf_check.json.

The only Japanese-language document is PROOF_ja.md. No Japanese PDF is included. The archive and English PDF are each below 400 MB.

## Preserved historical records and limits

results/draft01_rebuild.log, results/draft01_rebuild_metrics.json and results/draft01_pdf_check.json preserve the initial drafting-side records. Their old sizes, timings and hashes describe draft 01, not the final files.

The v3.26 event representation and v3.30 universal-placement theorem remain direct dependencies. The v3.30 arbitrary-walk closure proof and earlier global maximum-gap calculations were not rerun here. All 252,900 local-pair/profile combinations are covered by the twenty checked palette identifications and the proof; they were not individually submitted to the distance solver. The numbers 12,645 and 10,683 count aggregate profiles, not complete histories. The constructor does not minimize changed background records, and a profile does not determine a unique distance.
