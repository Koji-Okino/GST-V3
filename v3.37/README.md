# GST v3.37 · Final version

**Cost 29 Requires Three Changed Records, but Two Suffice at Cost 32**  
Koji Okino · SD Lab LLC · 15 December 2026  
DOI 10.5281/zenodo.25155711 · ORCID 0009-0003-9273-9813

## Question and answer

Fix one of the thirteen profiles in GST v3.36, Theorem 2, and require record 3 to have equal local paths. What sets of changed records can realize an exact sum of local distances? With two changes the intervals are 22–28 for records 7 and 17, 32–39 for records 7 and 15, and 30–39 for records 15 and 17 only when both boundaries have size five. Three changes are necessary and sufficient at 29. All costs from 22 through 55 occur.

The paper gives a test for prescribed ordered tuples of background paths, a formula for every support interval and exact generating functions for distinct tuples. Cuts and interleavings may vary. Distances exclude exchanges across records and rewrites on the retained record. The results are per profile, retained pair and endpoint triple.

## Reproduction

Extract the ZIP into its own directory. Use Linux or WSL, Python 3.11 or newer and g++ with C++17. Python uses only the standard library. Enable assertions throughout. Run from the extracted directory.

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/run.py --jobs 4 --rebuild
python3 -B code/check_tuples.py
```

The full run recomputes the results and examples in memory and compares their bytes, checks all 401,920 history pairs and compares the separate C++ enumeration. Use `--jobs 1` for one worker. For just the tables and C++ comparison use `python3 -B code/run.py --tables-only --rebuild`. The optional `--metrics ../metrics337.json` writes measurements outside the package. No verification step needs network access. The numerical processes set a 27,500,000,000-byte address-space limit. The C++ build runs in a temporary directory.

## Construct or test a tuple

Supply a b c e f in that order. Omitting the support selects a feasible support with the fewest changes at the requested cost. With no cost given, the constructor selects the lowest permitted cost.

```sh
python3 -B code/spectrum.py 17 19 14 5 3 --cost 29
python3 -B code/spectrum.py 17 19 14 5 3 --support 7 17 --cost 29
python3 -B code/spectrum.py 17 19 14 5 3 --support 7 15 --cost 32
python3 -B code/spectrum.py 19 17 14 5 5 --support 15 17 --cost 30 --endpoints 260 73 282
python3 -B code/spectrum.py 17 19 14 5 3 --paths examples/paths.json --out ../history.json
python3 -B code/spectrum.py 19 19 14 3 5 --paths examples/paths.json
```

The second request is infeasible. The fifth accepts the cost-22 example on a class L profile. The last rejects the same tuple on a class R profile. Use `--retained-pair 443 2 373` to replace the default (497,2,139). Input path indices refer to the chosen endpoints. When changing endpoints use the index map described in FORMAT.md. The constructor never replaces prescribed paths to make them feasible.

## Contents

- The English PDF and paper.tex are the manuscript and its source. PROOF_ja.md contains the Japanese proof. ZENODO.md supplies the registration text.
- FORMAT.md describes the tables, signs, endpoint transport and counts. REVIEW.md records the draft comparison and the final response. VALIDATION.md records what was run.
- code/spectrum.py implements the sign test, interval formula, tuple counting and construction. code/verify.py and code/run.py verify tables and histories. code/check_tuples.py tests preservation of supplied local paths. code/direct.cpp implements separate color enumeration and breadth-first distances.
- The inherited modules base, cuts, floors, graphs, model and query supply finite-model functions. Use only the v3.37 entry points above. Older standalone export modes belong to earlier packages. data/origin.json lists exact source hashes.
- data/thirteen_profiles.csv gives the profile order. results/ contains the coefficient table, local counts, sign tests, intervals, representative paths, summary and execution records. examples/ contains JSON inputs and outputs.
- SHA256SUMS.txt covers every member other than itself. The standalone English PDF is byte-identical to its archived copy.

Build the manuscript with TeX Live including mathpazo, helvet, courier, microtype, booktabs, TikZ and hyperref. Run `pdflatex -interaction=nonstopmode -halt-on-error paper.tex` twice in a working copy. Rebuilding may change file metadata.
