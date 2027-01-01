# Generative Structural Theory v3.14 — Minimum Witness Covers for Optimal Prefix Reads

Koji Okino · SD Lab LLC · Preprint · 2026-12-12  
DOI 10.5281/zenodo.25093453

A query is a set of distinct decoder cells. The collection of records is fixed. One record must satisfy all cells in a compatible query, and the choice may depend on the query. The unit of cost is one record. The bounds apply to queries of at most 38 cells at arbitrary finite length and at most 37 cells at six bits. The first numerical column also applies at every fixed length of seven bits or more.

| Task | Any finite length | Six bits |
|---|---:|---:|
| All compatible queries within the bound | 66 | 65 |
| Same task using only the v3.13 collection | 67 | 66 |
| Single deletions from the smallest obstructions | 40 | 39 |

For an entry point to the lower bound, see pages 4–5 of `GST_v3.14_EN.pdf` and the readable tables in `reproduction/index/`. The eight-page paper is typeset from `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for registration text and references and `REVIEW.md` for a summary of the seven verification topics. `LITERATURE.md` explains the role of each citation. `HANDOFF.md` identifies the two release files.

## Verify the archive

Use the extracted directory as the working directory. The default checks require Linux or WSL, Python 3.10 or newer with assertions enabled, and NumPy for the graph check. The recorded run used Python 3.12.16 and NumPy 2.3.5 on Linux. No solver or network access is needed for checking. The entry points set a per-process address-space limit of 27,500,000,000 bytes. Run sequentially.

```sh
sha256sum --check --quiet --strict SHA256SUMS.txt
python -B verify_counts.py
python -B verify_proof.py
python -B verify_lower.py
python -B check_graphs.py
```

- `verify_counts.py` checks the label assignments, the complete upper bounds, the 67 private queries and the deletion results. Inclusion and exclusion on individual vertices give disjoint branches. The four JSON result files at the root and three deletion files in the evidence directory are checked byte for byte across the four commands.
- `verify_proof.py` constructs the disjunctive CNF, checks every hinted RUP step and tests rejection of six malformed or incomplete proofs. Use it together with `verify_lower.py`. Absence of a witness in the supplied collections alone does not establish incompatibility.
- `verify_lower.py` checks the positive extensions, all pairs within the triples and the assignment of the 66 records to disjoint classes. The proof of necessity for arbitrary records is in the paper.
- `check_graphs.py` evolves the earlier cyclic representation, checks the projected cells and decodes frozen labels. Violated cells can require extra bits. The structural identification of graph classes is inherited.

These four commands are read-only. Do not use Python optimization flags or set PYTHONOPTIMIZE. The optional `--write-evidence` mode on the main checks overwrites expected results. Run `python -B reproduction/run_reproduction.py` only in a working copy, as it rewrites measurements and logs there. The monitoring scope is the 30 files in `reproduction/inputs_before.json`. The outer checksum list covers all distributed members except itself.

## Ask a query

```sh
python -B classify.py any 1 8 9 139
python -B classify.py six 1 8 9
```

Both examples return record 3. Use distinct IDs from 0 to 139. A compatible response contains a record ID, bit length and 45 integer labels, read from the least significant bit. For a fixed length of at least seven, zero-extend the high end. An incompatible response contains the catalogue ID. The program rejects queries beyond its bound. State, cell, catalogue, probe and record IDs start at zero. A record number refers to its own collection.

## Evidence map

| File or directory | Interpretation |
|---|---|
| `family.py`, `model.py` | Cell formulas, ordering, record checks, groups and ordered negative tests |
| `upstream/catalogue.csv` | The paired lists of 204 smallest obstructions |
| `upstream/records72.json`, `evidence/records.json` | Original and new record arrays. The field `removed` is the full violation set, recomputed from `labels` |
| `evidence/private72.json` | One query for each forced index of the original collection |
| `evidence/probes.json` | The 29 sets of added cells, with the common 28 cells omitted |
| `evidence/pair_witnesses.json` | Six additional compatibility witnesses used only for the two triples |
| `evidence/deletion_pack.json` | The ten additional pairs of catalogue ID and deleted cell in the packing of 40 |
| `evidence/deletion_designs*.json` | All 128 optimum deletion covers within each collection. Remove record 20 for the corresponding six-bit designs |
| `evidence/deletion_index.json` | Record IDs for the first 40-record design from the new collection. Rows follow catalogue order and columns follow increasing cell ID within that row |
| `proofs/cover_lrup.json` | Hinted RUP in JSON. Each row supplies a clause and a nonempty list of earlier clause indices. Addresses start at one, with generated CNF clauses first. There are no deletion instructions |
| `reproduction/index/` | Cell dictionary, records with old IDs when identical, full probes and witnesses, all 615 negative tests with first-occurrence indices |
| `SOURCES.csv` | Source paths and digests inside the preceding distribution |
| `reproduction/` | Run logs, alternative checks, search notes, compilation log and PDF comparison |

## Additional checks

```sh
python -B reproduction/check_queries.py
python -B reproduction/check_specializations.py
python -B reproduction/check_index.py
python -B reproduction/check_six.py
```

The first branches over all vertices of a shortest uncovered edge and exercises both catalogue lists, all indexed single deletions and invalid queries. The second reconstructs cell coordinates and replays the same proof for all 615 fixed choices at once, using structural clauses and fixed values. The third checks the readable indices against the data. The fourth verifies all 741 pairs of a six-bit packing and enumerates the direct product of its 39 witness choices. It compares the solutions with the two lists after record 20 is removed. These checks share data and mathematical assumptions with the main checks.

### Optional direct encoding

With python-sat 1.9.dev27 and its Glucose 4.2 backend, run `python -B reproduction/check_bits.py`. It reads `reproduction/index/negative.csv` and rebuilds the rows and triangles from coordinates. It makes one incremental SAT call per distinct family. The 270 bits of the 45 labels are explicit. Pair equality at depth h is the conjunction of equality at depth h−1 and agreement of the two new bits. At the first mandatory separation depth this conjunction must be false. There are no transitivity or three-state splitting clauses.

Within each parent class, the least-numbered state takes next bit zero. Swapping the children of any parent preserves every prefix equality, so this convention loses no solution. Each optional cell has a switch. For a given test only the switches of its requested cells outside the common intersection are assumed true. Other switches may be set false. This gives 4,199 variables and 20,975 clauses before assumptions.

The 521 UNSAT results are supplementary. The script also fixes all bits of 51 normalized witnesses in a fresh solver and tests every satisfied cell at once. The controls are records 21 through 65 of the new collection and the six witnesses for pairs within the triples. See `reproduction/bits.log`. The supplied RUP proof remains the certificate for the negative tests.

### Source, proof and typesetting

To verify extraction against the previous distribution, supply that ZIP separately to `python -B reproduction/check_source.py /path/to/GST_v3.13.zip`. Its SHA-256 is `f709f72c511c77f4396505f695c3e9efd7c910af1e4904a7cc9b717fca6acde7`. All data needed for the four main commands are included here.

To regenerate the proof, install python-sat 1.9.dev27 with CaDiCaL 1.9.5 and a C++17 g++ compiler. Run `python -B discovery/generate.py ../fresh-proof` with a new output directory. Compare `regeneration.json` there and the supplied `reproduction/regeneration.json`. A different build may give a different valid trace. The main verifier checks the supplied trace directly. See `reproduction/search_notes.md` for the role of the exploratory search.

To typeset, use Tectonic with the required TeX packages available and an existing separate build directory. The release used `tectonic --untrusted --reruns 1 --keep-logs --outdir ../build paper.tex` with Tectonic 0.17.0. Rendered pages are checked separately from delivery metadata.

The results are author-side checks. Independent scientific verification remains open.
