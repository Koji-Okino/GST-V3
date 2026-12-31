# GST v3.35 — Final version

**Three Local Rewrites Are Optimal, and Every Minimizer Changes Only Record 3**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149756 · ORCID 0009-0003-9273-9813

## Main result

For each of the 1,962 profiles requiring a background change in v3.34, the minimum sum of background local rewrite distances is three. Any number of background records may change, but every optimizer changes record 3 alone and uses its interval 273 -> 247. The optimal forward path pairs are (0,3) and (1,4), with their reversals in the opposite direction. The v3.34 boundary/exception test determines which directions occur.

The supplied summary of Claude comparison record 49 reports no new mathematical findings and one typography item (R1). This final version fixes the inline double-hyphen options and updates the release records. FINALIZATION.md separates that reported comparison from checks executed here. The full record 49 and checks49 files were not supplied, and the final-version supplement 01 remains pending. Both implementations use the same inherited finite model; external scientific replication is not claimed.

The objective excludes the retained record and exchanges between distinct records. It is not the distance between complete interleaved histories. It preserves only the five aggregate counts, not a supplied history, its full cut assignment or its event order.

## Reproduce

Use Python 3.11 or later and g++ with C++17 under Linux or WSL. Python numerical dependencies are standard-library only. Keep assertions enabled: no Python -O and no -DNDEBUG. All numerical processes and children inherit a 27,500,000,000-byte address-space limit.

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/run.py --rebuild --metrics ../metrics.json
```

The full run checks 21 inherited hashes, 12 local rule graphs, 1,226 local interval/contribution rows, all 69 scenarios and 135,378 exact counts, 7,848 optimal-pair decisions, all 5,772 witness records, 461,760 optimal histories, 10,683 matching histories and 15 saved examples. All generated tables and binary files are compared byte for byte. With --rebuild, the separate C++ palette and direct capacity enumeration is compiled and executed. Package members are unchanged; only an explicitly named metrics file is written.

For the finite exclusion without the full history sweep:

```sh
python3 -B code/verify.py --proof-only
```

This shorter command does not replace the full reproduction run.

## Decide and construct

The five arguments are a b c e f. The default retained pair is (497,2,139). Directions use the inherited orientation.

```sh
python3 -B code/optimal.py 21 14 14 5 7 --pair 1 4
python3 -B code/optimal.py 21 14 14 5 7 --pair 4 1 --endpoints 73 282 --out history.json
python3 -B code/optimal.py 21 15 15 5 6 --pair 0 4
python3 -B code/optimal.py 21 14 14 5 7 --record3-lower 260
python3 -B code/optimal.py 20 21 20 0 0 --record3-lower 260
python3 -B code/optimal.py 20 20 19 1 1
```

The third request rejects a feasible but nonoptimal pair; it does not silently switch paths. The fourth reports that the requested endpoint cannot attain cost three. It does not claim infeasibility at every higher cost. The fifth constructs matching paths at cost zero, and the last reports an impossible profile. The constructor accepts every retained pair and all four endpoint choices for records 17 and 18.

## Files

- paper.tex and GST_v3.35_EN.pdf: English manuscript and source.
- PROOF_ja.md: the Japanese proof and the only Japanese-language document. No Japanese PDF is included.
- ZENODO.md: title, five description paragraphs, six keywords and sole direct reference.
- FINALIZATION.md: changes from draft 01 and provenance of the supplied comparison summary.
- REVIEW.md, FORMAT.md and VALIDATION.md: review questions, exact formats and executed validation scope.
- code/optimal.py: cost formula, low-cost scenarios, optimum decision and constructor.
- code/verify.py: graph, contribution, exclusion, witness and full-history verification.
- code/independent.cpp and rebuild.py: separate palette and direct-capacity enumeration.
- code/document_check.py and run.py: document checks and reproduction entry point.
- Other code files: unchanged inherited support from v3.34, identified by data/origin.json. Their older version labels are provenance, not this release's version. Inherited standalone entry points are not the v3.35 reproduction command.
- data/posets.txt: all twelve endpoint posets, derived from the inherited graph data and checked against it.
- data/optimal_witnesses.bin: all 5,772 optimal profile/path-pair witnesses, 80,824 bytes.
- data/direction_witnesses.bin: the unchanged v3.34 fixed-direction witness file, checked as the corresponding subset.
- results/low_cost_counts.bin: all 135,378 exact scenario/profile counts, 541,528 bytes.
- results/scenarios.csv, local_options.csv and local_graphs.json: complete finite scenario and local-graph data.
- results/classification.csv: optimum values and optimal record-3 masks on all 12,656 formal profiles.
- examples/histories.json: fifteen saved requests and their outcomes.
- results/verification.json and independent.log: exact summary and separate-program receipt.
- results/pdf_check.json and readback files: PDF checks and saved-package reproduction.
- SHA256SUMS.txt: every other archive member, including the delivered PDF.

## PDF build

Use TeX Live with mathpazo, helvet, microtype, tikz and hyperref:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

PDF metadata can change on recompilation. The standalone delivery and archived PDF have identical bytes; saved/generated text and pixels are checked separately.

## Placement and limits

Keep draft 01 under `L: ...\V3\v3.35\work\draft01\`. Copy the final ZIP and English PDF to both `L: ...\V3\v3.35\` and `G:\マイドライブ\AI\V3\v3.35\`, then read back and compare SHA-256, every manifest entry and standalone/archive PDF identity. Files above 400 MB remain on the PC side only. The author performs the Zenodo upload.

L: and G: placement is a user-side step; neither drive is accessed in this preparation session. Saved-package recomputation concerns the prepared package and its immutable tested inputs; it does not assert a self-referential enclosing-ZIP hash.
