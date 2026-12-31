# GST v3.33 — Final version

**One Fixed Background Path Pair Suffices, but No Fixed Direction Does**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149730 · ORCID 0009-0003-9273-9813

## Result and scope

For every one of the 1,962 profiles requiring a background path change, record 3 can use the same unordered pair {0,3} on 273 -> 247. Exactly 558 profiles require the direction 0 -> 3, 480 require 3 -> 0, and 924 allow both. These counts apply separately to each of the twenty retained local pairs. All other background records can use path zero on both sides.

The complete admissible ordered-pair set is F={(0,3),(0,4),(1,3),(1,4)}, its reverse R, or F union R. Four unordered pairs are universal. No ordered pair is universal. An advance menu needs two ordered pairs; exactly sixteen two-entry menus suffice.

The minimum isolated record-3 path distance is three for every profile. This does not claim a three-move transformation of complete interleaved histories. The optimization holds the five aggregate counts fixed and restricts the sole changed background record to position 3. It does not preserve an existing history or complete cut assignment. The data retain the inherited orientation of the twenty universal pairs.

This final version incorporates the drafting-side Claude review reported in record 47, supplied by the author in the conversation. The report lists no new findings. Its scope and limits are summarized in REVIEW.md. Finalization reruns the distributed checks and regeneration, including the C++ computation, and inspects the rendered PDF. External scientific replication is not claimed.

## Reproduce

Use Linux or WSL, Python 3.11 or later, and g++ with C++17 support. Numerical Python dependencies are standard-library only. Native Windows Python does not supply the resource module; use WSL. Keep assertions enabled: no Python -O and no -DNDEBUG. Numerical processes and their children inherit an address-space ceiling of 27,500,000,000 bytes.

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/run.py --rebuild --metrics /outside/package/metrics.json
```

Every run checks all 125,568 profile/ordered-pair decisions, the complete 161,632-byte certificate, all 230,880 actual-history inputs across twenty retained pairs, all thirty stored examples, coordinate compression, the exact local rewrite graph and document tables. It checks fifteen inherited-file hashes. It does not modify package members; --metrics writes only to the explicitly requested path. A complete run can take several minutes because it reconstructs every witness on every retained pair.

With --rebuild, local tables, the profile CSV, the binary certificate, example inputs and expected results are regenerated and compared exactly. A separately compiled C++ program enumerates every original support and uses a separate zero-cost convolution on the remaining eight records. Its masks must equal the subset-sum results. The two algorithms share inherited finite graph data, so their agreement is not described as an external scientific replication.

## Construct a prescribed path pair

The five positional arguments are a b c e f. The default retained pair is 571 -> 497, local paths 2 and 139. With no --record-pair option, the constructor tries 0 -> 3 and otherwise uses 3 -> 0.

```sh
python3 -B code/path_pairs.py 14 26 14 1 0 --out history.json
python3 -B code/path_pairs.py 15 9 14 0 1 --record-pair 0 3
python3 -B code/path_pairs.py 15 9 14 0 1 --record-pair 3 0
python3 -B code/path_pairs.py 14 22 14 5 0 --record-pair 0 4
python3 -B code/path_pairs.py 14 22 14 5 0 --retained-pair 443 2 373
python3 -B code/path_pairs.py 20 21 20 0 0
python3 -B code/path_pairs.py 20 20 19 1 1
```

The first uses 3 -> 0. The third rejects an unavailable direction without substituting another pair. The fourth is feasible with isolated local distance four. The final two report a matching profile and structural impossibility, respectively. They do not assign a one-change witness. Outside counts, invalid path indices and outside retained pairs have distinct statuses.

The output history uses the inherited actual-history input format. Tied cuts on record 3 follow the requested event word, preserving the prescribed path. Other records use path zero. The inherited classifier reports a global distance for the constructed histories, but this version does not optimize it or execute an older-version distance solver anew.

## Archive contents

- paper.tex and GST_v3.33_EN.pdf: English paper and source.
- PROOF_ja.md: Japanese proof only; no Japanese PDF is supplied.
- ZENODO.md: title, description, keywords and sole direct reference.
- REVIEW.md: record-47 review summary, finalization changes and scope limits.
- FORMAT.md: pair-mask, binary-certificate and local-table specifications.
- VALIDATION.md: executed scope, resources, PDF inspection and saved-candidate readback.
- code/path_pairs.py: eighteen-point enumeration, subset-sum test, binary format and prescribed-path constructor.
- code/independent.cpp: original-support enumeration and the separate zero-cost convolution.
- code/rebuild.py: export of the shared finite inputs and comparison of the independent computation.
- code/verify.py: complete classification, all negative decisions, certificates and actual histories on all twenty pairs.
- code/examples.py, document_check.py and run.py: examples, document checks and reproduction entry point.
- code/base.py, cuts.py, floors.py, graphs.py, model.py, fixed.py, query.py and records.py: unchanged support inherited through final v3.32.
- data/origin.json: source archive/PDF identities and fifteen inherited-file hashes.
- data/v332_profiles.csv: all 12,656 source profiles, including the exact 1,962-profile target class.
- data/local_pairs.json: 1,556 local contribution witnesses over 64 ordered pairs.
- data/path_pair_witnesses.bin: all 11,544 positive profile/ordered-pair witnesses, 161,632 bytes.
- results/profiles.csv, verification.json and local_graph.json: exact classifications and the eight-path graph.
- results/full_supports.json and independent.log: twenty original-support computations and all eight zero-cost frontier sizes.
- results/pdf_check.json: PDF rendering, font, metadata and saved-byte checks.
- results/readback.json, readback_run.log and readback_metrics.json: saved-candidate identity and full regeneration from a fresh extraction.
- examples/histories.json: thirty actual-history examples.
- SHA256SUMS.txt: every other archive member, including the delivered English PDF.

## PDF build

Use TeX Live with mathpazo, helvet, microtype, tikz and hyperref:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

Saved PDF metadata can alter its bytes without changing its pages. The archive uses the retrieved final standalone PDF bytes. SHA256SUMS.txt records those bytes; local recompilation need not reproduce delivery metadata.

## Placement and review

Copy the final ZIP and English PDF to both `L: ...\V3\v3.33\` and `G:\マイドライブ\AI\V3\v3.33\`, then read back and compare SHA-256, every manifest entry and standalone/archive PDF identity. Files above 400 MB remain on the PC side only. The author performs the Zenodo upload.

L:/G: placement is a user-side step, not an access performed in this drafting session. The saved-candidate receipt hashes immutable tested inputs. Final sealing adds the readback receipts and updates validation/manifest only; it does not assert a self-referential hash of its enclosing ZIP.
