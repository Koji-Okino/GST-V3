# Generative Structural Theory v3.27

**Three Events Suffice to Detect Incompatible Crossing Minima**  
Preprint · Koji Okino · SD Lab LLC · 13 December 2026  
DOI 10.5281/zenodo.25125092 · ORCID 0009-0003-9273-9813

For a single retained nongraded interval, test all subsets of at most three events to decide whether one walk can attain every individual crossing minimum. Some triples fail although each of their pairs succeeds. The total unit-cost distance also depends on substitution counts and event multiplicities. Section 8 treats one family in ideal III.

Read GST_v3.27_EN.pdf or compile a copy of paper.tex with Tectonic in a separate directory. All three figures are drawn in the source. PROOF_ja.md gives the Japanese proof, ZENODO.md contains registration text, and REVIEW.md gives a verification checklist. The numerical checks share finite inputs. Independent scientific verification remains pending.

## Release additions

The five theorems, certificate forest, six original result tables and three example inputs are unchanged. Section 2 gives all four choices in row 626. Section 7 contrasts a minimal triple with a failing pair in the same grid. Section 9 distinguishes 243 indexed families from 91 classes up to relabeling. The corollary in Section 10 characterizes and realizes all ten multiplicity triples attaining the gap of 19 within the specified family. A complete route is supplied for each of these and for each equal multiplicity from 1 through 13.

## Reproduce the finite proof

Use a fresh extraction on Linux or WSL with Bash, Python 3.10 or later with the standard library, and a C++17 compiler. Tested with Python 3.12.16 and g++ 14.2.0. The entry point applies an address-space ceiling of 27,500,000,000 bytes inherited by child processes. Run the following in the extracted directory. Keep assertions enabled and send any new files outside the extraction.

```sh
sha256sum --quiet -c SHA256SUMS.txt
python3 -B code/records.py
bash run.sh
bash run.sh --rebuild
```

The first command checks all 48 manifest entries. The records script verifies the manifest, receipts, all four digits of row 626, weighted totals, first-step counts, mark queries, routes and recorded distances. The standard run checks the stored forest, reconstructs six tables, three examples and 23 routes, and compares their bytes. The last command also generates every witness tree from the input model and compares all 7,902,152 uncompressed bytes. Both proof runs build temporary executables. No network connection or earlier release is required for these commands.

## Ask a compatibility question

Run the full checks before using the query reader. The arguments are upper vertex, lower vertex, starting path index, ending path index, minimum length and optional marks in i,j notation. Use 0 for a free minimum length. Omit the marks to test the full grid. Indices start at zero. Paths are in lexicographic order by vertex sequence.

```sh
python3 -B code/query.py 571 530 2 31 4 0,4 1,5 3,2
python3 -B code/query.py 571 530 2 31 4 0,4 1,5
python3 -B code/query.py 571 530 2 31 0 0,4 1,5 3,2
python3 -B code/query.py 571 530 2 31 4 0,4 1,2
```

The four answers are false, true, false, false. The last pair has minima 3 and 1. Its second mark is outside the triple. The output lists sorted unique marks, their minima and walks realizing the minimal full matrices with costs restricted to these marks. On success, attaining_index identifies a walk. On failure, minimal_failure gives one inclusion-minimal subset obtained by successive deletions. These witnesses use digit zero. The compatibility answer holds for every minimum system by Theorem 1. This query ignores substitution counts and multiplicities. For unit costs see Sections 7 and 8.

## What is checked

- code/base.py reconstructs 593 vertices, the cover edges, the three sets of 65 source positions, 5,729 intervals, paths and local edits. The five input tables in data/ are exact copies from GST v3.26. data/origin.json gives the hashes. data/v326_boundary.json is that release's results/boundary.json.
- code/model.py validates rule sides and constant-length connectors. code/floors.py computes the constrained cover distances. results/rows.json records row, endpoints, number of options, internal rows, settings, ordered side tests and longest shortest connector, in that order.
- code/generate.cpp and code/verify.cpp share the model reader in code/model.hpp. The generator uses two sweeps. The verifier reconstructs witnesses using the two nearest legal images, checks one-step closure and tests all subsets of distinct nontrivial sets of attaining indices.
- code/census.py checks a second formulation of the subset test, interval counts and the complete ordered relations in Theorem 4. results/table.csv uses h=0 for free minimum length. Each size column counts cases with that many minimal matrices. The columns all, pairs_only and has_triple are disjoint. results/masks.txt gives frequency, list size, largest minimal failure size (0 for none), and the sorted nontrivial bit sets. results/summary.json includes totals, weighted counts and the selected path indices.
- code/detours.py keeps substitution depth in the height-four calculation. results/detours.json stores endpoints, rule digits, p, q, h, minimum depth, extra substitutions and a walk attaining the full bound.
- code/example.py checks the four-dimensional cost vectors, the three inputs and a breadth-first search on all 12,084 histories for equal1. The two 39-event cases use the proved formula and full route replay. All three inputs in examples/ are also readable by code/distance.py of GST v3.26. results/example.json contains all 41 local paths.

## Complete routes and comparison with GST v3.26

The file results/routes.json is keyed by the common multiplicity or by the maximizing triple. Each entry includes its input, K, L, d and a list of moves. Relative to the current list of step triples, an integer i exchanges positions i and i+1. A pair [i,n] replaces the n steps starting at i using the selected rule. All offsets start at zero. Record 6 uses paths 2 and 31. Every background record uses its path 0 on both sides.

The program code/routes.py generates all 23 inputs, checks their marks, builds the routes and replays all 6,252 moves using the full step triples. A replay establishes an upper bound. The four minimal cost vectors in Section 7 and Theorem 5 establish optimality. Only the three-event example uses exhaustive breadth-first search on complete histories.

For an optional comparison, extract GST v3.26 into a sibling directory named v326. Use a new destination for the exported inputs. The solver can choose a different optimal decomposition, as it does for equal01. Its optimum uses three substitutions and eleven crossings. The supplied route uses four substitutions and ten crossings. The retained substitution counts need not agree between tied optima.

~~~sh
python3 -B code/routes.py --export ../route_inputs
LC_ALL=C python3 -B ../v326/code/distance.py ../route_inputs/*.json > ../distances.log
cmp ../distances.log results/v326_distances.log
~~~

The three examples in examples/ are repeated under the keys equal01, equal13 and gap14_19_06. The route check runs without the previous solver. Reproducing the comparison log above requires that solver.

## Certificate encoding

Inflate data/forest.zlib as a zlib stream. Its uncompressed SHA-256 is 95892ae7d85b0821bf22be91e28fa148bcb26daf32c11992b0d68326bfa43f0e. Visit nongraded intervals in increasing lexicographic order of the two integer endpoints and then each starting path in index order. Each of 3,695 trees begins with a little-endian unsigned 32-bit node count followed by that many little-endian 32-bit words. Bit 31 flags a matrix retained in the final list. Bits 8 through 30 give the earlier parent index, and bits 0 through 7 index an outgoing edge at the parent, sorted by destination path index. The low 31 bits at the root are zero. Intermediate nodes may be unflagged.

## Optional provenance and full readback

Supply separate copies of the previous ZIP and PDF and of the standalone v3.27 PDF outside the extraction. Adjust the paths to their actual locations. The provenance command reads the previous files as data and verifies the hashes of all 45 entries of the previous manifest. The readback command repeats it and both proof runs. Comparison of the three logs is byte for byte. Elapsed times and peak memory in the JSON receipts describe the original runs only.

```sh
python3 -B code/model.py origin ../GST_v3.26.zip ../GST_v3.26_EN.pdf
python3 -B code/readback.py ../GST_v3.27_EN.pdf ../GST_v3.26.zip ../GST_v3.26_EN.pdf > ../replay.json
cmp ../replay.json results/readback.json
```

The payload hash covers sorted SHA-256 lines excluding the manifest and the readback receipt itself. The manifest covers the receipt. The enclosed PDF is the exact standalone distribution copy including its provenance metadata. TeX recompilation may change PDF bytes. The build check in results/pdf_check.json compares text and 144 dpi rendering across both source builds and the distribution copy. It checks link strings only.
