# Discovery and proof generation

The search supplied witnesses and conjectured complete lists. The main verification uses explicit labels, finite enumeration and two refutations. It does not depend on the search order or a solver's claim of completeness.

## How the data were found

1. Starting with the unique adequate 67-record subset of the old collection, the exploratory script `history/reduceone.py` checked a few two-record removals. Dropping old IDs 23 and 67 left 36 compatible uncovered queries. The initial exploratory call to the inherited minima routine passed integer masks where cell iterables were expected. The input was corrected and the search repeated before interpreting the results. The corrected replay is in `reproduction/reduceone.log`. This small trial supplied an example only. The exhaustive retention upper bound is in Section 7 of the paper.
2. The 36 queries have the same joint requirement as role 62a. The early search `history/enum1.py` found the eight minimal extra records for the requirement, saved in `prime.json` with `prime.log`. The search then used projections to locate the restrictions on the two size-three classes.
3. `history/footprint.py` searches for six-bit solutions by prefix equivalence. It minimizes a current projected violation set by attempting to enforce individual cells while preserving all earlier successes. After each output it excludes that set and all supersets. `project62.json` and `project61.json` contain 19 and 16 projected sets, respectively. Each row has the projected violations, labels, and full violations. `fit.py` explores pairs. `rect.py` builds the 32 closed sides. The certificate checks the required 9 and 14 exclusions directly.
4. `run_slots.py` and `run_base.py` used all cells outside each requirement as the projection. The 11 role lists have names beginning with `slot` and the 29 probe lists begin with `B`. The search limit of 100 entries per list was never reached. The largest list, Q4, has 83 entries. The projected runs used a separate cap of 500. The local proof rules out missing entries independently of either cap.
5. `groups.py` joins the local lists into group options. `block.py` looks for a compatible query whose nonempty failure product escapes the products already seen. Each successful search adds one clause excluding all subproducts of its failure product. The first run retained 738 queries in `q.json`. Its terminal statistics field reads `None` because the solver had already closed. `count.py` removed contained products and kept 49 representatives in `keep.json`. Both files omit the 21 obligatory cells. The paired proof in `proofs/global.json` establishes completeness of the final 49 directly.
6. `rebuild.py` reconstructs the four primary data files byte for byte in memory. It combines repeated violation sets, giving priority to matching v3.14 labels, then v3.13 labels, then a search witness. Sets are sorted by size and increasing cell list. It assembles `excluded.json` from the projected lists, restores the 21 common cells to each test and sorts the full tests lexicographically. The initial packaging replay needed a path correction for two historical inputs when launched from the archive root. Both are now located relative to the history directory. The saved inputs were unchanged.

The history scripts preserve the exploratory conventions. Their input root in `basics.py` points to `previous/` in this archive. Run the rescan driver in a fresh destination to avoid replacing preserved history. Raw solver witnesses, search order and timings can vary across environments.

## Repeat the search or regenerate the proofs

The recorded solver was CaDiCaL 1.9.5 through `python-sat==1.9.dev27`. Proof conversion uses g++ with C++17 and `previous/discovery/rup_hints.cpp`. The rescan uses the PySAT sequential cardinality encoding. The final global proof uses the explicit counter in `formulas.py`. From the archive root choose new, nonexistent output directories.

```sh
python -B discovery/rescan.py ../scan-v315
python -B discovery/regenerate.py local ../local-v315
python -B discovery/regenerate.py global ../global-v315
cmp proofs/local.json ../local-v315/local.json
cmp proofs/global.json ../global-v315/global.json
```

The rescan compares the 40 lists as sets of violations, checks realized labels and compares the 49 failure products. The proof generators emit DIMACS, a raw proof, a converter executable, hinted JSON and a run record. Their exit checks include a direct replay. The repeated runs in the recorded environment gave byte-identical proof JSON for both formulas. See `reproduction/generate_*.json`, `reproduction/confirm-*.log` and `reproduction/regeneration.json`. Different solver builds can produce different valid traces. The first check for a new trace is validity against the reconstructed formula.

## Scope of the secondary checks

The second implementation in `reproduction/check_alt.py` rebuilds the clauses and replays the supplied traces. It shares the mathematical encoding, instance, group data and proof sequences. The inclusion–exclusion check uses the 23 distinguishing tests and the same group choices. Its suffix cache is bounded to 192 entries. It reproduces all 408 nonzero coefficients after merging signed intersections, then checks 1,000 index round trips and 16 retention designs over the two regimes. These are internal cross-checks.
