# GST v3.37 — Final validation

Final version · 15 December 2026 · DOI 10.5281/zenodo.25155711

## Input identity and source scope

The attached research-draft ZIP has SHA-256 `b36dff8c71ed0a38346f201461be459be2cb5dcbb1e5f896296415c48e977390`, matching the digest supplied by the author. Its 43 files were extracted and all 42 manifest entries passed. The separately attached English PDF is byte-identical to the archived draft PDF.

The final code, data, expected numerical tables and examples are byte-identical to this draft. The thirteen inherited files pass their source hashes in data/origin.json. That file records the v3.36 archive digest and DOI; the earlier archive itself was not retrieved again in this finalization. The final changes are document clarifications, release status and execution records, described in REVIEW.md.

## Full rerun on the saved attachment

Commands were executed from a clean extraction, with assertions enabled:

```sh
python3 -B code/run.py --jobs 4 --rebuild --metrics ../metrics.json
python3 -B code/check_tuples.py
```

Both commands exited with status zero. All 43 extracted files remained unchanged. results/execution.json lists the input archive digest, all input hashes and measured execution data. Logs are results/rebuild.log and results/fixed.log.

| Check | Result |
|---|---|
| Finite graphs | 12 intervals, 1,887 paths and 5,308 undirected edges; every edge is an adjacent incomparable swap |
| Sign criterion | All 351 cases reproduced; 86 feasible |
| Block enumeration | 16,777,216 color assignments, 3,620 with target counts |
| Local distances | 2,313,053 ordered pairs computed by C++ breadth-first search |
| Local tables and full counts | Python and C++ agree byte for byte |
| Support intervals | 168 profile/support combinations; each is one integer interval |
| Cost and witness tables | 442 profile/cost rows and 2,512 positive profile/support/cost rows |
| Full histories | 2,512 × 20 × 8 = 401,920 pairs passed |
| Prescribed paths | 56,160 decisions passed; all 13,760 positive constructions preserved supplied indices |
| Common example | The cost-22 tuple and its reversal cover all thirteen profiles |
| Endpoint change | Every count at 247 is exactly four times its counterpart at 260 |

The Python program counts inversion distances and applies the generating polynomials. The C++ program separately enumerates linear extensions and block colors, computes graph distances by breadth-first search, and convolves disjoint sign classes. Both calculations share the finite model. This is a separate implementation check, not independent validation of the research model.

The full main run took 54.522 seconds with Python 3.12.16. Peak parent RSS was 25,403,392 bytes, maximum reported worker RSS 22,102,016 bytes and peak child RSS 175,722,496 bytes. These are per-process maxima, not a measured aggregate peak. Numerical processes set a 27,500,000,000-byte address-space limit. g++ compiles in a temporary directory.

## Documents and release integrity

The final English PDF has seven pages. The two clarifications in Section 1 give the adjacent-swap argument for inversion distance and define the set J explicitly. The Japanese proof agrees. The final TeX pass has no warnings, overfull boxes or underfull boxes. All final pages were rendered and visually inspected. All fonts are embedded with Unicode mappings. The delivered standalone PDF was read back and has identical extracted text and rendered pixels to the inspected TeX build on all seven pages. Its exact bytes are included in the archive. See results/pdf_check.json for the PDF digest and checks.

The final archive manifest covers every other member. A fresh extraction is checked against that manifest and against the standalone PDF; tables and C++ results are recomputed from the final archive. The final archive and standalone PDF contain the same PDF bytes.

## Limits and pending comparison

The large tuple counts are exact finite sums; the history tests reconstruct one representative for every positive profile/support/cost coefficient on each retained pair and endpoint configuration. They do not enumerate every interleaved history. The claims apply only to the thirteen saturated profiles with record 3 matched. No older global-distance solver or broader generalization is tested.

The supplied draft comparison is summarized in REVIEW.md. Its original 59 files and reported external-drive readbacks were not inspected here. The proposed supplementary comparison 01 of the final package remains pending.
