# GST v3.38 - Executed checks

Final version - 15 December 2026 - DOI 10.5281/zenodo.25155746

## Sources and saved inputs

The source draft ZIP has SHA-256 `5edc2bef2aadc9e2356fec7e06baf3a7994aaf7a6d2a5b526c7a404ba1e0d55b`. All 37 manifest entries passed. The final GST v3.37 ZIP was retrieved and its SHA-256 `a936714bb7d34529c6ba75d81c1f6d86e9d955323bae08c1679f69aa2db3544a` and all 14 inherited files were verified against data/origin.json. The v3.37 global counting sweep was not repeated.

The distributed verifier was executed from the extracted draft. A new snapshot, repro/numerical_inputs.zip, then closed all 26 numerical source, data, result and example files, unchanged from that draft. The snapshot was freshly extracted and its full verifier executed successfully. Every extracted input remained unchanged. Its digest is `cf9617b53250b3609130d245d6d25dc8bae26b924948a175b7881ac4cbb81ca1`. The individual hashes, execution status and measurements are in results/execution.json; results/rebuild.log contains the output. The unavailable historical draft snapshot is not presented as this new snapshot.

## Checks and counts

| Check | Result |
|---|---|
| Local graph distances | All 2,313,053 ordered local pairs, by C++ BFS |
| Strict descent | 2,311,642 nonminimum-state checks passed |
| Local connectivity | All eleven sublevels at minimum + 1 connected |
| Local tables | Eleven rows agreed with Python inversion counts |
| Regions | Ten class/pattern rows and eight compatible intersection rows |
| Exact-sign edges | Twenty edges; each retains a common pattern |
| Component counts | All 57 ceilings, 0 through 56, matched |
| Reversal walks | All 54,432 essential cost-22 tuples constructed |
| Walk vertices | 4,626,720 occurrences; 1,161,648 distinct essential vertices |
| Sharp construction | Every walk has 84 moves, peak cost 42 and peak changed-record count 3 |
| Complete histories | All 40,800 standard-walk reconstructions passed |

Every local activation and reversal route is checked for legal adjacent swaps before composition. The verifier checks cost and feasibility for every distinct essential vertex, and length and maxima for every walk. Four fixed choices at records 2 and 12 multiply the walk count to all 217,728 cost-22 tuples per fixed common path at record 3.

The complete-history sweep uses the 85 standard-walk vertices at three D profiles, twenty retained pairs and eight endpoint configurations. It uses the last common path at record 3 for each endpoint and preserves all supplied path indices. C++ independently implements local BFS from posets.txt; Python uses inversion counts. Both computations use the inherited finite model and the stated sign criterion.

## Runtime and resource limit

The saved-input run took 22.380 seconds with Python 3.12.16. Peak parent RSS was 220,463,104 bytes and peak child RSS was 152,883,200 bytes. These are separate process maxima, not a simultaneous total. Numerical processes set a 27,500,000,000-byte address-space limit. The verifier compiles C++ in a temporary directory and requires no network.

## Comparison status and limits

The user-provided summary of comparison record 52 reports zero findings. The original checking artifacts were not retrieved or rerun in this session. RELEASE.md separates the received reports from the computations actually performed here. The reported direct tuple-graph enumeration covered only ceilings through 23. The remaining component counts follow from the proof and the verified local properties, not direct enumeration of the entire tuple graph.

The reversal theorem applies to the three D profiles. The component theorem applies to all thirteen profiles with a fixed common record-3 path. Allowing that common path to vary across vertices gives eight or two disjoint copies. The retained path pair and all local endpoints stay fixed. Cuts and interleavings may be chosen anew without charge; 84 is not a rewrite-distance claim for fixed complete interleaved histories.

## Documents and release integrity

The English manuscript is rebuilt for the final release with pdfLaTeX. All seven pages were rendered and visually inspected. The final TeX pass has no warnings or overfull/underfull boxes. All twelve fonts are embedded and have Unicode mappings. The saved PDF was read back; its text and rendered pixels match the inspected build on all seven pages. results/pdf_check.json records its page rendering, font and saved-file checks. The PDF in the distribution is the exact standalone delivered PDF. SHA256SUMS.txt covers every other distribution member, including the nested numerical-input snapshot. The final ZIP is freshly extracted, checked against its manifest and numerical snapshot, and run through the complete verifier before delivery.
