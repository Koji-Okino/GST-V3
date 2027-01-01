# Generative Structural Theory v3.15 — 2,288,053,248 Reduced Minimum Witness Covers for Optimal Prefix Reads

Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813  
Preprint · 13 December 2026 · DOI 10.5281/zenodo.25107704

Read `GST_v3.15_EN.pdf` for the argument and `PROOF_ja.md` for the Japanese proof. The finite problem has 45 states and 140 distinct nonsingleton cells. One record must solve a whole query. The query bound is 38 at arbitrary finite length and at each fixed length of at least seven bits, or 37 at six bits.

We count unordered families of attainable violation sets. A reduced record admits no attainable proper subset of its violations. The count of 2,288,053,248 concerns **reduced minimum profiles**. The same count holds in both regimes. Different labels that induce the same violations count once. Reduction of an arbitrary minimum cover need not be specified uniquely.

## Four covers to inspect directly

The JSON files below include all 45 integer labels of every record. Use the low bits first. A record entry gives `bits`, `labels` and `removed`, the last being its zero-based list of violated cells. The table uses the arbitrary-length regime. To obtain a six-bit design, remove the entry with `bits=7`. Its sole violation is cell 139. Both totals in the last two columns then decrease by one.

| File under `examples/` | Index in the full reduced enumeration | Total violations | Original v3.13 records retained |
|---|---:|---:|---:|
| `least_violations.json` | 396601920 | 216 | 52 |
| `most_old_reduced.json` | 580347459 | 231 | 57 |
| `v314.json` | 580748061 | 237 | 57 |
| `most_old_unrestricted.json` | Outside the reduced enumeration | 434 | 65 |

The first example minimizes total violations, then maximizes retention. The second maximizes retention within the reduced class, then minimizes violations. The third reproduces the v3.14 records in dictionary order. The fourth maximizes retention without imposing reduction, then minimizes violations. Each is a minimum cover of 66 records. Each has been tested directly against the full obstruction catalogue by enumerating smallest hitting sets.

The five CSV files in `examples/` give the states, cells, record dictionary, the 49 representative tests and all 408 nonzero joint counts. The dictionary columns `possible` and `universal` refer to the reduced solutions at the 38-cell bound. A blank historical ID means there is no identical label record in that collection. The joint table gives both regimes on each line.

## Obtain any reduced minimum profile

Use Linux or WSL with Python 3.10 or newer, assertions enabled. Run from the extracted root. Commands write JSON to standard output. All indices start at zero.

```sh
python -B profiles.py 396601920 --labels
python -B profiles.py 0 --cost 216
python -B profiles.py 0 --six --cost 215 --query 1 8 9
python -B profiles.py 580748061
python -B profiles.py 2288053247
```

Without a cost filter the valid indices are 0 through 2288053247. With `--cost`, indices refer to the filtered class, so use 0 through 49151 for cost 216, or 215 with `--six`. The output includes the class size. The query option accepts distinct cell IDs in 0 through 139 within the applicable size limit. It returns either a record with its labels or an obstruction ID from `previous/upstream/catalogue.csv`. At a fixed length above the supplied width, pad the high end with zeros.

The Python functions `profiles.rank(ids, cost=None)` and `profiles.unrank(index, cost=None)` use the 66-record regime. For the inverse map from a six-bit design restore dictionary ID 20 and add one to the specified cost. The order of variable groups is `profiles.ORDER`. Each group's options are ordered as in `data/profiles.json`. Within a pair the smaller ID comes first.

## Retain as many original records as possible

```sh
python -B reuse.py 127
python -B reuse.py 118 --six
```

Delete v3.13 IDs 23, 42, 43, 50, 52, 58 and 67, and omit ID 20 at six bits. Add a single v3.15 record from IDs 118, 119, 120, 121, 124, 125, 126 or 127. ID 127 is the exact v3.14 record 65. All eight minimize the extra violations. More generally any replacement solving the 44 cells in `data/reuse.json` under `required_union` works. These are the union of 36 separate queries. The query size limit is unchanged.

## Verify the results

Check integrity before running anything that writes output. The manifest includes every archive entry except itself. The six main checks need no SAT solver. The graph check requires NumPy. Do not use optimized Python or set `PYTHONOPTIMIZE`. The programs use the Linux address-space limit of 27,500,000,000 bytes. Run them sequentially.

```sh
sha256sum --check --strict --quiet SHA256SUMS.txt
python -B verify_previous.py
python -B verify_lists.py
python -B verify_proofs.py
python -B verify_profiles.py
python -B verify_reuse.py
python -B verify_graphs.py
```

1. Compare the 30 inherited files to `SOURCES.csv` and replay the v3.14 finite checks. An optional argument pointing to the original `GST_v3.14.zip` additionally checks its digest, monitored file list and all 30 byte strings.
2. Recompute the dictionary violations, closed sides, roles, lists and group options.
3. Rebuild the two formulas and check every RUP lemma, clause address and final contradiction. Six invalid controls per formula must be rejected.
4. Count failure masks, identify the necessary tests, compute the joint spectrum, test the index maps and locate the v3.14 example.
5. Verify the retention bound, the unique retained subset, its 36 compatible holes and all eight best repairs.
6. Use the earlier cyclic graph representation to check the layer and prefix recoveries for 147 representatives. The stored graph result uses a local index listing the 139 possible dictionary IDs in ascending order, followed by the other eight retained old IDs in ascending order.

Further read-only checks use the same inputs.

```sh
python -B discovery/rebuild.py
python -B reproduction/check_alt.py
python -B reproduction/check_product.py
python -B reproduction/check_examples.py
python -B reproduction/check_queries.py
```

These reconstruct the four primary data files from preserved search output, rebuild and recheck the two new formulas by a second implementation, run inclusion–exclusion and extra access tests, and reproduce all nine example files. The last command checks the query interface against all 408 indexed obstructions, 15,300 single-deletion occurrences and eight invalid inputs. See `discovery/search_notes.md` for optional search and proof generation.

## Files and provenance

- `instance.py` defines the data, groups and 63 local obligations. `formulas.py` defines the two counterexample formulas. The solver-free verifier reads the hinted proofs in `proofs/`.
- `data/records.json` gives 222 distinct records, beginning with the 21 forced singletons. `lists.json` maps requirements to dictionary IDs. `excluded.json` gives the maximal excluded sides. `tests.json` gives the 49 representative queries. Their order defines test indices.
- `data/local.json`, `proof_results.json`, `profiles.json`, `reuse.json` and `graph_results.json` hold recomputable results. In particular, `profiles.json` lists the options by group, the options used, private test counts, possible and universal IDs, and the full spectrum.
- `previous/` preserves the monitored v3.14 inputs byte for byte, including the v3.13 obstruction catalogue and original 72 records, the v3.14 cover, probes, code and certificate. The inner `previous/SOURCES.csv` belongs to that release.
- `reproduction/` contains logs, input hashes, environment and run summaries. The optional `python -B reproduction/run.py` writes logs in place. Run it on a disposable copy. The six primary commands above are read-only. Avoid write flags on the original extraction.
- `paper.tex` is the English source. The release was typeset with Tectonic 0.17.0 using `tectonic --untrusted --keep-logs paper.tex` in a separate directory. The delivered PDF includes provenance metadata. The page comparison is recorded in `reproduction/pdf_delivery_check.json`. `ZENODO.md` gives the registration fields. `REVIEW.md` summarizes seven verification topics. See `LITERATURE.md` for the role of each reference, `CHECKS.txt` for the measured results and `HANDOFF.md` for the release files.

The six main runs used Python 3.12.16 and NumPy 2.3.5. All returned zero. All 52 monitored files were unchanged. The largest per-command resident peak reported by the run harness was 517,509,120 bytes. This is an observed value under the recorded environment. The graph interpretation relies on earlier structural classifications. The calculations are author-side checks. Independent scientific verification remains open.
