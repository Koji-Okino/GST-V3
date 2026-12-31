# GST v3.22 · A Larger Local Rewrite Diameter Can Give a Smaller Product Diameter

Preprint · Koji Okino · SD Lab LLC · 13 December 2026  
DOI 10.5281/zenodo.25124176 · ORCID 0009-0003-9273-9813

Fix one of the minimum reusable systems of GST v3.20. Each selected local rewrite and each exchange of adjacent steps on different records costs one. Ideal III has diameter 1,169 when the choices at 403, 424, 454 and 477 agree and 1,168 otherwise. In each of I, II and III the same four endpoint pairs for that ideal attain its maximum under every system.

At position 6 of III, replacing the local endpoint 443 by 448 can reduce the local diameter from 18 to 17, yet it increases the product diameter throughout the family in Theorem 3. A prefix can shorten temporarily at 443. Section 11 isolates this effect in a different pair of histories. Every shortest route for that example goes through length 48.

## Read and inspect

- The 13-page English paper and its source `paper.tex` contain two diagrams. The Japanese proof is `PROOF_ja.md`. Use the five paragraphs under Description in `ZENODO.md` for this release. The verification checklist is in `REVIEW.md`.
- Sections 3–7 give a grouping bound for arbitrary interleavings. The single-marker formula of Section 10 applies when the other positions are graded and occupy a single block in each of the two input histories. Their steps may separate during a transformation.
- Sections 2 and 8 distinguish all maximizers. The statements about I and the value for II use v3.21. The classification for II and the value and classification for III are proved here.
- All indices start at zero. Use `sha256sum -c SHA256SUMS.txt` in the extracted root. The manifest excludes itself.

## Try the six examples

Run individual commands from the extracted root. Each prints JSON. The first three return full transformations for ideal III. The last three return marked routes for the fixed focal pair in Section 11.

```bash
python3 -B parent/code/transform.py examples/standard_start.json examples/standard_target.json
python3 -B parent/code/transform.py examples/standard_start.json examples/standard_target.json --bits 0001
python3 -B parent/code/transform.py examples/ones_start.json examples/ones_target.json --bits 1111
python3 -B code/marker.py --floor 9 --m 41
python3 -B code/marker.py --floor 8 --m 41
python3 -B code/marker.py --floor 7 --m 41
```

| Command | Input stem | System ID | Marked cost | Exchanges | Local moves | Distance | File in examples |
|---|---|---:|---:|---:|---:|---:|---|
| 1 | standard | 0 | — | 1,090 | 79 | 1,169 | standard_moves.json |
| 2 | standard | 1179648 | — | 1,090 | 78 | 1,168 | mixed_moves.json |
| 3 | ones | 7284326400 | — | 1,090 | 79 | 1,169 | ones_moves.json |
| 4 | block | 0 | 387 | 1,090 | 77 | 1,167 | floor9_moves.json |
| 5 | block | 0 | 346 | 1,049 | 77 | 1,126 | floor8_moves.json |
| 6 | block | 0 | 306 | 1,008 | 78 | 1,086 | floor7_moves.json |

For each stem use the corresponding `_start.json` and `_target.json`. Commands 1 and 2 use the same pair. The third uses a different first projection at position 7. Commands 4–6 use one common pair with lower vertices 443 and 255 at positions 6 and 7, distinct from the maximizing endpoints. The floor is the least allowed length at position 6, so add 41 for the total length floor. For these three cases add the background cost of 780 to the marked cost. The inherited grouping routine has no floor option.

A marked state is [path index, number of focal steps before the marker]. The trace lists [previous state, next state, local move or null]. A null move crosses one focal step at cost m. The option `--m` takes any positive integer. The choice `--system` can change the rule system. The formulas in Section 11 use system zero. Run `python3 -B code/examples.py` to reconstruct all six full step lists and compare with the saved outputs.

## Histories, rules and moves

- Each input has unordered `start` and `end` lists of 65 vertex IDs and an ordered `steps` list of [old vertex, new vertex] downward covers. Vertices and the 771 standard rows are in `parent/parent/data/vertices.json` and `parent/parent/data/bridges.json`.
- In `parent/data/catalogue.json` the 23 variable rows appear in increasing order. Each digit selects an option, with the last digit varying fastest. Use `--system` with an integer from 0 to 4458050224127. For the inherited command, `--bits` sets only rows 403, 424, 454 and 477, with zero in all other rows.
- In the current step list, [i, -1] exchanges steps i and i+1 on different records. The move [i, row, side] replaces the consecutive edges of the indicated side at offset i by the opposite side of the selected option. The field `bridges` counts local moves. The lower and upper bounds agree in these examples.
- The verification implements the definitions for violation profiles. Different realizations of one profile do not count as separate vertices. At any fixed width of at least seven the extra exceptional record of the corresponding problem has no moves.

## Reproduction

Use Linux or WSL with Bash, Python 3.10 or later, assertions enabled, and a C++17 compiler compatible with g++. The inherited default and full calculations need GMP development libraries and the population-count builtin. Full mode also needs NumPy. Temporary storage must permit execution. Use Python with `-B` to keep the inherited tree unchanged. No network is needed for the calculations.

Choose one of the first three commands. The remaining commands are separate checks.

```bash
bash run.sh local
bash run.sh
bash run.sh full
python3 -B validation/bfs.py
python3 -B validation/documents.py
python3 -B validation/links.py
python3 -B validation/equality.py
python3 -B validation/description.py
python3 -B validation/records.py
python3 -B validation/records.py --replay
```

All three shell modes verify 238 inherited files and run the new calculations. The default adds the v3.21 default checks. Full mode substitutes the v3.21 full checks. To compare directly with a separate copy of the preceding final ZIP, run `python3 -B code/check_parent.py /path/to/GST_v3.21.zip`. The current calculations use the packaged inputs only. Omit the internal generation option `--write` when verifying.

The optional BFS command compares a second complete census with `data/scan.txt`. The document check compares tables, data, references, registration fields and the six example commands. The records check validates the manifest, the log hashes, the composition of the default and full logs and the distributed PDF digest. Its replay option also repeats the local calculation, the two additional mathematical checks and the document check. Each output is compared with its archived log.

The check `validation/links.py` recovers the forced components and tests every option of the ten active variable rows across the two intervals. The check `validation/equality.py` recovers the cover graph from the vertex cell sets, constructs the two sides of each marked cut and tracks all triples along shortest paths. A triple gives crossings, local moves and the least focal length visited. These checks use the same inherited inputs as the main calculation.

To compare a registration draft or a published description with the release, copy only its five paragraphs to a UTF-8 text file outside the extracted tree. Separate paragraphs by a blank line. Run `python3 -B validation/description.py /path/to/description.txt`. The check compares the text with five fixed SHA-256 digests after normalizing whitespace. It reports changed paragraph numbers and detects a change in the number of paragraphs. It does not contact Zenodo.

Tectonic can build the English PDF from `paper.tex` with mathpazo, Helvetica, Courier, microtype, booktabs, fancyhdr, TikZ and hyperref. Timestamps, fonts and metadata can vary across builds. The supplied PDF is the reference for byte comparison.

## Proof data

`data/II.json` and `data/III.json` are generated by `code/proof.py`. Paths are lexicographically ordered by their entire vertex sequence before any length restriction. The following keys describe the certificates.

- `proof.components` gives length, count and forced diameter. In III indices 0 through 3 denote A through D. The variable rows in `links` give edges of the component graph.
- Each entry of `proof.prices` includes the prefix of length r, cost bound c, last rule and one triple per choice. A triple gives the total cost including that last rule, followed by the two path indices just before and after the last move, both in the interval of the original prefix. Breadth-first search uses forced rules up to that last move.
- `proof.pairs` gives p, q, d, K, Q and the sufficient bound on m. The 17 rows for III and one for II cover all long pairs beyond the ordinary local allowance. The cutoffs 33 and 18 are sufficient. Their optimality remains open.
- `source` records the heights, best lower vertices away from positions 6 and 7, and the exclusion bound for deficient height. The two `backgrounds` records count all lower endpoints and then reduced lower endpoints. The second is a subset of the first.

Each row of `data/scan.txt` gives the assignment index, full diameter and maximum distances for length pairs 77, 78, 79, 88, 89 and 99. These pairs specify the two endpoint paths of a rewrite, with all intermediate lengths allowed. Rows 626, 631, 689, 705, 718, 725, 736, 745 and 756 have radices 4, 4, 4, 4, 2, 2, 2, 2 and 4, respectively. The last digit varies fastest. Each assignment extends to 272,097,792 full systems.

## Measurements for the release

| Calculation | Seconds | Peak child RSS in bytes | Stem under results |
|---|---:|---:|---|
| Current version only | 12.777 | 86,564,864 | local |
| Default with inherited default checks | 117.681 | 178,212,864 | replay |
| Full with inherited full checks | 698.332 | 517,300,224 | full |
| Second local enumeration | 61.521 | 53,608,448 | bfs |
| Component pairs for all options | 0.101 | 22,077,440 | links |
| Equality for all shortest marked routes | 0.364 | 23,187,456 | equality |

Each stem identifies a JSON record and a log. The per-process address-space limit was 27,500,000,000 bytes. The RSS column is the largest maximum resident size reported for a child process on Linux. Timings are specific to this run. Some commands ran concurrently.

The default and full logs contain the v3.21 default and full outputs between the first input check and the new calculations. The files beginning with `v321_final_` preserve those earlier records. In particular, the full mode includes 65,053,380 inherited graph recoveries. The file `results/input_check.json` records the input hashes, the comparison with the v3.21 archive and 265 unchanged files. These comprise the inherited tree, the main runner, all code, data and examples, and the five original validation files other than the record checker. The default, local and second enumeration outputs match the input logs byte for byte.

The two scans share finite inputs. The first uses explicit substitutions from cell inclusion and reachability by radius. The second uses contextual edges and breadth-first search from 388 paths for each assignment. The two methods agree in all eight columns. Other checks include both background polynomials, 221,952 and 33,611 threshold-count combinations, the marked graph by exact crossing count, 128 extremal constructions and six replays.

The PDF record covers the distributed English PDF and its comparison with the typeset pages. Hyperlink targets were compared as strings in that check. The document check compares nine tables with 54 data rows and six references. The order, distance and counting arguments rely on the shared finite inputs. All checks here are preparation checks. Independent scientific verification remains pending.
