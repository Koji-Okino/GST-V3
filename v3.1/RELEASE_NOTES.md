# GST v3.1 research draft 02

11 December 2026 · DOI 10.5281/zenodo.25053238

## Relation to v3.0

GST v3.0 research draft 03 is the immutable baseline. Its graph construction,
rule, encounter table and whole-state reconstruction are reused. The new work
classifies continuations beyond the one-arrival trace, including a detected
second arrival. It supplies a complete rooted-ball invariant, an infinite-history
classification, word factors conditional on the visible prefix, and future counts
within each such history class.

No v3.0 file or earlier review record was modified. The two included model files
are byte-identical to forecast.py and graphs.py from v3.0 draft 03, renamed to
v30_model.py and v30_graphs.py. SOURCES.csv records archive and member hashes.

## Changes since draft 01

- Defined the total gap S over all n−1 inter-packet gaps, including the empty sum.
- Explained why N ≥ 76 suffices to include a second arrival and confined the results to the stated range. The inequality U_N ≥ 44 also holds at N = 75.
- Detailed the far-side bound for completed records, aligned the Japanese first-detection endpoint with the English proof, and gave the 1 + 2 + 5 count at update 98.
- Distinguished canonical-window history comparisons from direct adjacency decoding of 725 rooted balls in Section 7.
- Linked the paper's citations and both DOI references. The release Version field is v3.1; this working package is research draft 02.
- The computational programs, reference results, figure data and provenance inventory are byte-identical to draft 01.

## Review handoff

Record 14 applies to draft 01: the reported reading and mathematical review covered 15 items without executing the programs. Preserve draft 01 and that record. Place this candidate in V3/v3.1/work/draft02/ and append a new record for the changes above. Check Sections 1, 3, 6 and 7, the Japanese proof, both linked DOI entries and the registration Version. The author-side replay and package checks are reported in CHECKS.txt. Independent verification remains open.

After version confirmation, copy the ZIP and standalone English PDF to both
directories below, then read back and compare full SHA-256 values:

```
L:\深度Ω\20260223ZENODO送付用\20260829全ては構造から\V3\v3.1\
G:\マイドライブ\AI\V3\v3.1\
```

Keep this work draft and earlier versions. Zenodo upload is performed by the author.
