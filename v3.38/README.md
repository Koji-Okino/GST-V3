# GST v3.38 · Final version

**Reversing a Cost-22 Path Tuple Requires 84 Moves and a Cost Ceiling of 42**  
Koji Okino · SD Lab LLC · 15 December 2026  
DOI 10.5281/zenodo.25155746 · ORCID 0009-0003-9273-9813

## Question and answer

When each intermediate ordered tuple must realize the same profile, how hard is it to reach the reversal of a cost-22 tuple? For each of the three class D profiles in GST v3.37, every such reversal needs exactly 84 single-path moves and a minimum peak cost of 42. One walk attains both bounds and uses at most three changed records. The unconstrained tuple distance is 44.

The paper also classifies the connected components at every upper cost ceiling for all thirteen profiles. Fix the common path at record 3 when using its table. If that common path varies over vertices, multiply the component counts by eight at endpoint 247 or two at endpoint 260. The graph then has that many components even at large ceilings.

A move swaps adjacent incomparable events in one local path on one side. Cuts and interleavings are chosen anew at each vertex. Their changes are not counted. The result is not a distance between fixed complete interleaved histories.

## Reproduction

Extract into an empty directory. Use Linux or WSL, Python 3.11 or later and g++ supporting C++17. Python requires only its standard library. Keep assertions enabled.

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/verify.py
python3 -B code/barriers.py components 30
python3 -B code/barriers.py components 42
python3 -B code/barriers.py reverse --out ../reversal.json
```

The verifier recompiles the C++ calculation in a temporary directory, compares all expected tables, constructs all 54,432 essential reversal walks and reconstructs 40,800 complete history pairs. It normally writes no package files. Use `--metrics ../metrics.json` for runtime measurements outside the archive. `--write` deliberately regenerates the expected results and example and should be used only in a working copy. No numerical check requires network access. Numerical processes set a 27,500,000,000-byte address-space limit.

## Prescribed inputs

The constructor accepts a JSON object with the nine record numbers as keys and two local path indices as each value. See the first `paths` object in examples/reversal.json. Paths at record 3 must match. The input must be a feasible cost-22 tuple for one of the three D profiles. The output contains all 85 vertices, with the original endpoints and every fixed matched path preserved.

```sh
python3 -B code/barriers.py reverse --profile 20 16 15 5 5 --endpoints 260 73 282 --out ../reversal.json
python3 -B code/barriers.py reverse --paths ../paths.json --retained 443 2 373 --out ../reversal.json
```

The default retained pair is (497,2,139), with endpoints (247,72,281). The default profile is the first D profile. Path indices always refer to the selected endpoints. Only the v3.38 entry points above are supported; earlier export modes in inherited modules belong to their source versions.

## Files

- The English PDF and paper.tex give the manuscript. PROOF_ja.md is the only Japanese document. There is no Japanese PDF.
- ZENODO.md contains the registration text. REVIEW.md retains the comparison questions and records their reported disposition. VALIDATION.md states the executed checks and limits.
- code/barriers.py constructs walks and computes the component table. code/verify.py checks the results. code/direct.cpp supplies the separate local BFS calculation.
- data/origin.json records hashes of inherited files and the source archive. The finite model is unchanged from GST v3.37.
- FORMAT.md explains the tables. examples/reversal.json gives the standard 84-move walk. results/ contains the tables, summary and execution records.
- RELEASE.md records the finalization changes and the provenance and limits of the supplied comparison summary.
- repro/numerical_inputs.zip contains the 26 numerical source, data, result and example files, with hashes in results/execution.json. It is a new snapshot of the unchanged draft inputs; it is not the historical draft snapshot.
- SHA256SUMS.txt covers every other archive member. The standalone English PDF and the archived PDF have identical bytes.

Build the English manuscript with TeX Live including mathpazo, helvet, courier, microtype, booktabs, TikZ and hyperref. Run `pdflatex -interaction=nonstopmode -halt-on-error paper.tex` twice in a working copy. A rebuilt PDF can differ in file metadata.
