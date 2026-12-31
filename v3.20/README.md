# Generative Structural Theory v3.20

**Rewriting Saturated Reduction Histories in Blocks of at Most Four Steps**

Final version · 13 December 2026 · DOI 10.5281/zenodo.25124149  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## Main question

Keep both ends of a saturated reduction history fixed. Replace a consecutive run of steps by a saturated run with the same ends. How large must the longer of the two runs be to connect all histories?

In the union of the three reduction ideals of GST v3.18, the sharp bound is **four steps per side of a replacement**. The number of replacements can be larger. With adjacent exchanges on different records available, 771 reusable one-record rules are necessary and sufficient. If every rule includes all unchanged records and exchanges are counted separately for each full pair of ends, the minimum is 98,326,972,394,864,640. Each rule is reversible.

For a fixed pair the possible lengths fill an integer interval. The difference between its extremes is at most three. The following counts include equal endpoints.

| Difference | All comparable pairs | Pairs with a reduced lower endpoint |
|---:|---:|---:|
| 0 | 31,983,147,731,879,830,886,400 | 15,401,013,902,505,000 |
| 1 | 519,745,795,024,086,094,464 | 832,528,619,707,500 |
| 2 | 1,421,879,008,525,747,200 | 8,434,613,835,000 |
| 3 | 9,354,467,161,353,600 | 188,032,792,500 |
| Total | 32,504,324,760,379,604,081,664 | 16,242,165,168,840,000 |

## Read and reproduce

The English paper is `GST_v3.20_EN.pdf`. The archive includes its source `paper.tex`, the Japanese proof `PROOF_ja.md`, the registration text `ZENODO.md` and the response to the eight review questions in `REVIEW.md`. The logic of the computation is outlined in `discovery/README.md`. The paper was built with Tectonic. Typesetting is separate from numerical replay.

Extract the archive to a new directory and run the following commands at its root on Linux or WSL. Keep Python assertions enabled. The default reproduction requires Bash, Python 3.10 or later, a C++17 compiler and the GMP development libraries. No network access is required. New numerical code uses the Python standard library. The recorded run capped address space at 27,500,000,000 bytes.

```bash
sha256sum -c SHA256SUMS.txt
bash run.sh
python3 -B validation/check_manuscripts.py
```

The default script checks the hashes of all 175 inherited inputs, runs the v3.19 default suite and then performs the current calculations and tests. The separate manuscript check compares tables, length witnesses and the figure with the data. For a shorter run using the saved parent results, use `bash run.sh local`. This still checks the parent hashes. For an optional longer run including older inherited checks, install NumPy and use `bash run.sh full`.

To compare the inherited files directly with an existing final parent ZIP, give its path to `python3 -B code/check_parent.py /path/to/GST_v3.19.zip`. The parent ZIP itself is unnecessary for replay. Its SHA-256 is `ce16b25e5991a628f74324914a0956d8ca1cbb5b7879f745e0d0a9d206253a3f`. The parent tree holds only the inputs needed by the suites. The original archive's other documents are not duplicated. The scripts compare generated data with saved files by default. The `--write` option of the generators is for regenerating a working copy.

## Try the examples

```bash
python3 -B code/choose.py --minimum 6 --spread 3 --length 9 --index last
python3 -B code/choose.py --rank examples/spread_short.json
python3 -B code/rewrite.py examples/six_short.json examples/six_long.json
python3 -B code/choose.py --population terminal --minimum 10 --spread 3 --pair 0 --length 13 --index last
python3 -B code/rewrite.py examples/terminal_short.json examples/terminal_long.json
```

All five commands print JSON to standard output. A pair index is conditional on the population, shortest saturated length and spread. A history index is conditional on the pair and requested length. Both indices start at zero and accept `last`. The default indices are zero. The default length is the minimum. The default population is `all`, the minimum is 6 and the spread is 3. Read `data/census.json` to find valid triples.

| Population | Allowed upper profile | Allowed lower profile |
|---|---|---|
| `all` | Entire union | Any descendant, including itself |
| `terminal` | Entire union | Any reduced descendant, including itself when reduced |
| `I`, `II` or `III` | Exactly that source | Any reduced descendant of that source |

`--rank` reads `population`, the unordered vertex ID lists `start` and `end`, and the ordered list `steps` of vertex ID pairs. It recomputes the indices from these fields. Labels and descriptive fields in the input do not affect rank. A separately tested record realization accompanies each generated example. The transformer reads both endpoint lists and step sequences. It checks each path against the entire union, disregards the population tag, and requires identical unordered endpoints. In a move, `at` is a zero-based offset in the current step list. Replace `remove` by `insert`. The rule is `swap` or the zero-based row of `data/bridges.json`. Output is replayed before return. The algorithm does not optimize the total number of changes.

Each row below gives the shared base name for `examples/*_short.json`, `*_long.json` and `*_rewrite.json`. All other coordinates are reduced and unchanged.

| Base name | Changing local endpoints | Lengths | Reduced bottom |
|---|---|---|---|
| `six` | 565 → 530 | 2–3 | No |
| `four` | 349 → 299 | 3–4 | Yes |
| `spread` | 571 → 530 and 349 → 299 | 6–9 | No |
| `terminal` | 571 → 443 and 349 → 299 | 10–13 | Yes |

The first two rows appear in Figure 1. Their product is the separate 84-state graph in Section 8. The last two rows share one starting profile. In these examples the upper profile is below source III. Selecting `--population III` instead fixes the full source as the starting profile.

## Data and identifiers

- `data/vertices.json` has one entry for each of the 593 local sets that occur in the union. It gives cell IDs, a six-bit label at each of the 45 states, reduced dictionary IDs and the local vertex IDs of all immediate lower neighbours. Vertex IDs sort by the integer mask using all 140 cells. The larger inherited dictionary used in part of the calculation also contains 37 sets outside the region.
- `data/intervals.json` stores rows `[upper, lower, coefficients]`. The entry at index k counts saturated chains of k steps for those ends. The 5,729 intervals include all 593 singleton intervals.
- `data/bridges.json` stores the two interior components, the path counts and the lexicographically first vertex path through each component of every disconnected case. The selected sides are a minimum reusable system when combined with independent exchanges.
- `data/census.json` gives the cap summaries, both minimum system counts in prime-exponent form, and endpoint counts. Each `by_minimum_and_spread` row is `[shortest length, spread, number of pairs]`. `sources` fixes an upper endpoint. `ideals` allows all upper endpoints below a source. `disjoint` uses I, II outside I, and III in that order. `union` adds the disjoint parts.
- `data/parent.json` identifies the exact v3.19 inputs in `parent/`. The v3.18 cap and pattern tables are under `parent/parent/data/`. State, cell, vertex, cap, dictionary and position IDs are separate zero-based namespaces. Vertex 299, for instance, is dictionary entry 48 with cells 18, 27, 63 and 109.

## Checks and limitations

The final default and full replays each ran under an address-space limit of 27,500,000,000 bytes per process. The reported peak is the largest child-process maximum resident set. It excludes any sum across concurrent processes.

| Run | Command | Seconds | Peak child RSS in bytes | Results under `results/` |
|---|---|---:|---:|---|
| Final default | `bash run.sh` | 82.050 | 177,934,336 | `final_replay.json`, `final_replay.log` |
| Final full | `bash run.sh full` | 677.278 | 517,554,176 | `final_replay_full.json`, `final_replay_full.log` |

Both runs exited successfully. The full run includes the older finite proof checks and 65,053,380 graph recoveries across the four combinations of ring size and storage time. The final default output agrees byte for byte with the draft output. The full run repeats the v3.19 full suite before the v3.20 computations. The archived v3.19 run in `results/inherited_v319/` is distinct from the new full run. The files `results/replay.*`, `results/manuscripts.log` and `results/pdf_check.json` document research draft 01.

`code/check_local.py` rebuilds the cells, derives violation sets from labels, enumerates all local chains, groups chains by shared interior vertices and tests connectivity under the supplied rules. `code/check_global.py` checks integer products without carries, recovers every v3.19 saturated coefficient, counts concrete rules by prefix accumulation and applies the product criterion to 1,286,208 comparable pairs on 9,800 states. `code/check_product.py` constructs the full small graph on 84 states directly. `code/check_selector.py` tests indices, cover properties, labels, transformations and rejection cases.

### Additional release checks

The following two checks run separately from all three modes of `run.sh`. Both require only the Python standard library on Linux or WSL.

```bash
python3 -B validation/check_interiors.py
python3 -B validation/check_path_order.py
```

The first program computes the components of every open interval on the 9,800-state product directly from the order. All 85,737 disconnected pairs and their interval sizes agree with the criterion in Section 5. It also permits arbitrary bounded replacements on local paths and the 84-state product. The second program tests the indexing code against explicit path orderings and checks ranks on both sides of the boundaries between upper classes. See `results/final_interiors.log` and `results/final_path_order.log`.

The remaining release checks are recorded in `results/parent_archive_check.json`, `results/final_manuscripts.log` and `results/final_pdf_check.json`. The review response in `REVIEW.md` separates the earlier review from the additional computations. All checks share inherited inputs. Independent scientific verification remains open.

The four-step lower bound persists in the unrestricted order by downward closure. The four-step upper bound, the maximum spread of three and the totals concern the stated union. The width transfer concerns violation profiles. Distinct binary labels of the same profile are identified throughout.
