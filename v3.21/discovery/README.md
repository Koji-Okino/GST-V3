# Inspecting the computations

The decisive difference is between the cover graph, whose vertices are violation sets, and the rewrite graph, whose vertices are saturated paths. The first graph gives exchange lower bounds. The second gives local rewrite distances.

## Reducing the search

1. `code/metric.py` imports the v3.20 path and endpoint conventions. For each rule, one reference side identifies every possible surrounding context. Replacing the reference side by either selected side enumerates the candidate edges in that context. The two sides have the same endpoints and can always be spliced into the same exterior.
2. `code/census.py` uses just the 748 forced rows for an upper bound. Each row of `data/local.json` contains [upper, lower, maximum length, U, components]. Each component entry contains [path count, diameter]. In `data/bounds.json`, each high entry contains [lower vertex, U] at full height. U is an upper bound, and need not equal the actual diameter.
3. `code/critical.py` removes the four length-changing edges for 383 to 302. In `data/critical.json` the anchor and option indices refer to the sorted list of all 335 paths, without splitting it by length. The layers refer to local vertex IDs. The two lists of entry minima for each word concern Y and C in that order.
4. `data/graded.json` lists the 15 graded intervals admitting any variable row. A case's diameters run through lexicographic binary words on its listed bits. The 64 patterns count improved local endpoint pairs at position 7. Multiply these counts by the appropriate per_interval background factor to obtain profile counts. The populations include equality.
5. `code/witness.py` builds the five saved transformations and samples one setting of the remaining rows for each of the 16 binary words. It tests four lower choices in each of I and II, giving 128 extremal constructions. The remaining 601 cases sample by population, minimum and spread, with seed 25124158 for the full sequence. Index checks include 1,004 requests and all individual variable digits. There are 15 invalid requests.

## Separate calculations

`validation/audit.py` derives covers from the inherited vertex sets, uses explicit subpath substitutions and propagates reachability to stabilization. It checks all forced component data, the 72 graded cases, cap bounds, inclusion-exclusion totals and saved transformations. The exchange certificates are checked with the specific block patterns and the cover distance.

`validation/scan.py` reconstructs the 56-vertex interval and its bridge choices directly from inclusion. The two paths of a rule have no common internal vertex. Removing the common exterior of a path pair therefore identifies the only possible one-rule substitution. The script considers every pair and passes the edges to `validation/scan.cpp`, which advances all reachability sets synchronously. Immediately before the first full round, the missing ordered pairs are exactly the diametral pairs. Halving their count removes orientation.

`data/scan.txt` has no header. Its fields are the assignment index, diameter, number of unordered diametral pairs, and number of those pairs consisting of two seven-step paths with some pair of cut vertices at cover distance seven. The index uses row order (403,404,424,427,454,457,477,482), radices (2,9,2,9,2,9,2,9) and the last digit varies fastest. These indices are local to this interval. The last two fields agree in every row. The main proof needs only the specified witnesses.

None of these computations enumerates every complete catalogue or every global profile pair individually. Independence of the row choices, the product decomposition and the bounds in the paper supply that extension. The inherited hypotheses and the role of each data set are common to the preparation checks.

## Additional release tests

### The 2,880 graded endpoint pairs

Run `python3 -B validation/check_graded.py`. This is a new reproducible sample. The original case list was unavailable. The test uses the three disjoint upper classes I, II outside I, and III. In each class, it takes the 15 graded intervals with variable rules at position 7 in lexicographic endpoint order and the 64 words in lexicographic order on rows (367,385,477,454,424,403). For the remaining positions it selects graded pairs using deterministic SHA-256 values. The other rule digits vary too. The script checks that all 2,880 unordered pairs of profiles are distinct, with a specified upper and lower profile in each pair.

The three upper classes come from the inherited selector. As a reference, the script uses the inclusion order and explicit substitution routines in `validation/audit.py`. It enumerates the local paths and runs breadth-first searches to obtain local diameters and attaining paths. It then concatenates the two sets of paths in opposite orders. The diameter returned by `fixed_ends` and both bounds returned by `transform` must equal the reference sum. The test reverses the order of the records in one endpoint list of each input. It also compares each diameter with its value in the standard system.

The sample contains 1,080 improvements by one. This is a count for the specific test design. The global counts in Section 10 follow from the product formula. To compare samples the program hashes one compact JSON array per line, with a final newline on each line. The fields are upper class (0 through 2), local pair, six-bit word as an integer, system number, sorted upper profile, sorted lower profile, length, exchanges, sum of local diameters, and improvement. See `results/final_graded.log`.

### A marker in the critical interval

Run `python3 -B validation/check_cuts.py`. For each sequence of local vertices insert one step of another coordinate at any cut, including the two ends. A marker after k local steps observes the vertex at index k. A substitution is possible if its consecutive block lies wholly before or wholly after the marker. The offset of the marker changes by the change in length of a preceding block. In this test only, all choices are available together and substitutions are free. Exchanging the marker with an adjacent step costs one. This relaxation can only lower the required exchange count.

The graph has 2,660 marked states, 2,325 exchange edges, 5,340 length-preserving substitution edges and 180 length-changing substitution edges. For one representative of each of the 56 observed vertices, a zero-one breadth-first search is compared to ordinary distance in the undirected cover graph. All 148,960 comparisons agree. In particular no sequence of shortenings and expansions can reduce the marker cost from vertex 381 to vertex 356 below seven. The proof of Lemma 3 explains why the individual lower bounds add for separate marked steps. See `results/final_cuts.log`.
