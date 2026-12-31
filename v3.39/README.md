# GST v3.39 - Final version

**Exact Distances between Cost-22 Path Tuples, with Diameter 110**  
Koji Okino - SD Lab LLC - 15 December 2026  
DOI 10.5281/zenodo.25192956 - ORCID 0009-0003-9273-9813

## Result and scope

For any two feasible cost-22 tuples in the GST v3.38 family, with one common path at record 3 fixed, the exact distance is 2(E+X) for equal orientations and 84+2E for opposite orientations. E is the sum of internal event-pair order differences at records 2, 7, 12, 15 and 17. X counts cross-component order differences between the common paths at record 15.

Distances are measured in the full feasible tuple graph; intermediate tuples need not have cost 22. The three equal-boundary profiles have restricted diameter 110. The other ten have diameter 66. Shortest walks simultaneously attain the least possible peak cost and least possible peak number of changed records. Distinct common record-3 paths lie in disconnected copies.

Cuts and interleavings may be reset at every vertex without charge. The retained ordered pair and all local endpoints remain fixed. These are not rewrite distances between fixed complete interleaved histories, and 110 is not claimed as the diameter of the entire feasible tuple graph.

## Reproduction

Use Linux or WSL, Python 3.11 or later and g++ supporting C++17. Python uses only its standard library. Keep assertions enabled. Extract the distribution into an empty directory and run:

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/verify.py
python3 -B code/minima.py --example diameter --out ../diameter.json
python3 -B code/minima.py --example same --out ../same.json
python3 -B code/minima.py --example reversal --out ../reversal.json
```

The verifier compiles C++ in a temporary directory. It checks local factors, exact signed visits and distance distributions; 25,492 structured constructions; 2,080 transported constructions; and 192,640 complete-history reconstructions. A run in the recorded environment took about two minutes. It compares expected bytes in memory and does not change the package. Optional `--metrics ../metrics.json` saves runtime measurements outside the package. `--write` deliberately replaces expected tables and examples and is for a separate working copy only.

Numerical processes impose a 27,500,000,000-byte address-space limit. No numerical step requires network access.

## Prescribed endpoints

Each input file is a JSON object with the nine positive-height record numbers as keys and two local path indices per value. Copy a `paths` object from an example. Both inputs must be feasible cost-22 tuples for the selected profile and have the same common path at record 3. Path indices refer to the selected endpoint configuration.

```sh
python3 -B code/minima.py --source ../first.json --target ../second.json --profile 20 16 15 5 5 --endpoints 260 73 282 --retained 497 2 139 --out ../walk.json
```

The `--example` option uses its documented canonical profile, retained pair and endpoints. Profile, endpoint and retained-pair options apply to prescribed `--source`/`--target` inputs. All output vertices preserve the endpoints and retained pair. Only minima.py and verify.py are supported entry points for this version; inherited modules retain their source-version export modes.

## Contents

- The English PDF and paper.tex contain the manuscript. PROOF_ja.md is the only Japanese document. There is no Japanese PDF.
- ZENODO.md contains registration text. REVIEW.md records the comparison scope and the clarification to the abstract. VALIDATION.md distinguishes proofs, separate implementations, structured sweeps and unexecuted checks.
- code/minima.py gives the distance formulas and shortest-walk constructor. code/verify.py recomputes the package. code/direct.cpp supplies BFS and signed-visit checks using only data/posets.txt.
- data/origin.json records the final v3.38 source archive and the 16 inherited file hashes. data/origin338.json preserves the earlier provenance record.
- results/ contains exact factor and distance tables and execution records. FORMAT.md defines their fields.
- examples/diameter.json, same.json and reversal.json contain walks of 110, 66 and 84 moves, respectively.
- repro/numerical_inputs.zip is a closed snapshot of all 28 numerical source, input, expected-output and example files. It can be extracted into an empty directory and verified there with the same command. Its digest and individual input hashes appear in results/execution.json.
- SHA256SUMS.txt covers every other distribution member. The standalone and archived English PDFs have identical bytes.

Build paper.tex with a complete TeX Live installation including mathpazo, helvet, courier, microtype, booktabs, TikZ and hyperref. Run pdfLaTeX twice. Rebuilt file metadata can differ.
