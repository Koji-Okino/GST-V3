# Generative Structural Theory v3.28

**Two Rule Choices Determine Whether the Rewrite Gap Reaches 43 Moves**  
Preprint · Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149661 · ORCID 0009-0003-9273-9813

With one nongraded record retained, the largest difference between exact distance and the separate lower bound is 43. A fixed minimum reusable system admits an example precisely for digits 626 = 1 and 756 = 2. Theorem 2 identifies the 60 path pairs up to reversal. Theorem 3 gives 13 realizable multiplicity splits for each pair. The proof addresses existence on each pair. Classification of every maximizing placement and the case of two retained records remain open here.

Read GST_v3.28_EN.pdf. The source paper.tex includes all three figures. Compile a copy with Tectonic in a separate directory. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the registration text. REVIEW.md lists eight checks for review. The reported calculations share finite input tables. Independent scientific verification is pending.

## Section 6 verification

The comparison between the common subgraph and the union graph determines the number of substitutions at h = H−1. For the individual crossing minima, Section 6 uses the cover formula of Section 10 and GST v3.27, Theorem 3. The records script also checks each mark directly on all 60 pairs. It uses 0–1 breadth-first search on a path and one cut. Exclude paths shorter than h and remember whether h has been visited. An exterior substitution costs zero, and moving the cut by one costs one.

| Graph at exact minimum h | Mark A | Mark B |
| --- | ---: | ---: |
| Union with 626 = 1 and 756 = 2 | 2 | i−2 |
| Any system extending those digits, by Lemma 1 | 2 | i−2 |
| Common subgraph of fixed and single-option edges | 2 | i+1 |

For example, paths 2 and 138 from 571 to 497 have h = 5 and i = 5. The B minimum is three in every allowed system and six in the common subgraph. This check minimizes crossings alone. The cost of simulating a substitution matters again in the upper proof. The five theorems, two lemmas, upper certificate and numerical tables are unchanged.

## Reproduce the proof

Use a fresh extraction on Linux or WSL with Bash, Python 3.10 or later, the Python standard library and a C++17 compiler. Tests used Python 3.12.16 and g++ 14.2.0. Use -B for Python and keep assertions enabled. Run from the extracted directory. Redirect any new files outside it. The checks run offline and need no earlier archive.

~~~sh
sha256sum --quiet -c SHA256SUMS.txt
python3 -B code/records.py
bash run.sh > ../check28.log
cmp ../check28.log results/check.log
bash run.sh --rebuild > ../rebuild28.log
cmp ../rebuild28.log results/rebuild.log
~~~

The first two commands check the exact file set, 46 hashes, recorded receipts, PDF and source digests, selected text tables, assignments, the Section 6 crossing minima, example routes and comparison logs. The standard run reconstructs the model and verifies every upper bound from the supplied walks. It computes the lower bounds, checks all potential inequalities, generates the full examples, constructs 780 pairs of histories and compares the result files. The rebuild also regenerates the upper witnesses and requires equality of all 10,827,231 uncompressed bytes. Both runs use temporary directories. To select another compiler set CXX to its executable name.

The address-space limit is 27,500,000,000 bytes per process, inherited by child programs. Processes performing the proof stages run sequentially. The recorded checking and rebuilding runs took 24.980 and 30.386 seconds. Maximum child RSS was 141,004,800 and 162,086,912 bytes, respectively. These figures describe those runs. They exclude TeX compilation and the separate older-solver comparisons.

## Map of the calculations

- code/base.py constructs the inclusion order, its covers, the three sources, path lists and local substitutions from five inherited tables. Class D has an event representation. Class E consists of the other graded intervals, used as background only with matching paths. N denotes nongraded intervals. Positions, path numbers, digits, rule rows and cuts all start at zero.
- code/model.py computes the constant-length connections for 23 variable rows and the union graph of contextual substitutions. code/floors.py computes the matrices M_h. In results/model.json each costs entry gives the number of internal settings, ordered side comparisons, longest link and the list of price increments above one. Intervals give upper vertex, lower vertex, path count, directed edge count and local setting count. The criterion lists P and Q in that order. The background totals include every admissible graded interval.
- code/model.hpp reads this model, filters options and enumerates cases. code/generate.cpp searches for short weighted certificates. code/verify.cpp reconstructs the crossing matrix by propagation from all legal exterior cuts, computes the relaxed number of substitutions by BFS and checks integer inequalities for every mark. The proof only requires the explicit walks. No optimality assumption about the certificate generator is used.
- results/upper.csv has 89 rows in mode 0, five in mode 1 and four in mode 2. In mode 2 the six restrictions are counted separately. Columns one, two and three count certificates by number of walks. The column largest_bound uses 41 events. Outside the five special intervals, the verifier requires zero slope, making that value valid at every event count. The at43 column counts the surviving primary cases.
- code/sharp.py compares the common and enlarged graphs, then checks both endpoints of the multiplicity range with two moving cuts. The program recomputes the distance labels and checks each edge inequality. results/sharp.json records the two terminal costs excluding K and the largest certified one-mark bound for each path pair. Full label arrays are generated in memory.
- code/detours.py searches the exact cost labels by substitution depth. code/witness.py constructs all 780 pairs of histories and runs through the 446,550 moves. results/witness.json contains the record intervals, actual subsets, 60 common walks, four worked examples and the original path-pair calculation. A common walk entry gives v, p, q, i and the sequence of path indices. Each example row gives h, r_h, L_h minus K, constrained joint cost minus K and a minimizing walk. The four examples include 2,126 individual moves. An integer k exchanges steps k and k+1. A pair [k,n] replaces n consecutive steps starting at k using the selected rule. Offsets refer to the current step list. code/audit.py replays these moves, checks the census denominators and compares the stored v3.26 outputs.
- In examples/ the fields first and second are words of record positions. Each intervals entry gives the two endpoint vertices and the initial and final path indices. An omitted digit is zero. The 43-move example also occurs in the 780-input family. A shortest walk in a comparison log may differ from the common walk in the proof.

## Upper certificate format

The file data/upper.zlib is a single zlib stream. The inflated SHA-256 is 6a9199d0f216df9e4079bb6bff8857b3ebad602a3fe8d4cb3bad169be4184ab9. There is no header. Visit the 89 intervals in ascending (upper,lower) order. Within an interval enumerate starting paths p by lexicographic vertex sequence. For each p perform the following before advancing to the next p.

1. Form the list of q at least p, in ascending order. For each q take every distinct path length h present and at most both input lengths in ascending order. Read one certificate per (q,h) with every digit free.
2. If the interval goes from 571 to one of 530, 497, 489, 479 or 443, repeat the list with all digits zero.
3. Keep only the entries in the product of Theorem 2 at h = H−1. For each of (626,0), (626,2), (626,3), (756,0), (756,1), (756,3), in that order, read the filtered list once with just that row fixed.

A certificate begins with the number of walks from one to three. Each walk has a positive weight, its number of edges and that many zero-based outgoing edge indices. Every field is a single unsigned byte. Sort outgoing edges by destination after restricting the options. The total weight is at most seven. All 1,050,783 walks must end at the stated q. The verifier rejects missing and trailing bytes.

## Optional provenance and readback

Place the separate v3.28 PDF and the final v3.27 ZIP and PDF in the parent directory. The earlier archive and PDF are used only as data. data/origin.json includes the expected digests. The first command verifies all 48 entries of the previous manifest, its enclosed PDF and the five inherited tables. The second reruns that comparison and both proof modes, checks the separate PDF, and verifies that the extraction was unchanged.

~~~sh
python3 -B code/model.py origin ../GST_v3.27.zip ../GST_v3.27_EN.pdf
python3 -B code/readback.py ../GST_v3.28_EN.pdf ../GST_v3.27.zip ../GST_v3.27_EN.pdf > ../again28.json
cmp ../again28.json results/readback.json
~~~

The readback receipt hashes sorted manifest lines except for itself and SHA256SUMS.txt. The manifest covers the receipt. The three pairs of log and JSON files in results/ record commands, outputs, resource measurements and exit status. results/pdf_check.json records comparison of the distributed PDF against two builds, including page text and 144 dpi RGB renders. Link checks compare strings only.

## Optional comparison with the earlier distance solver

Extract the final v3.26 archive to a sibling directory named v326. Use a new path for the 780 exported inputs. The exported files set all 21 other digits to zero. Uniformity in these digits follows from the graph bounds in Sections 3 to 7. The v3.26 solver checks the exact distances for the exported setting.

~~~sh
export LC_ALL=C
python3 -B code/export.py ../inputs28
python3 -B ../v326/code/distance.py ../inputs28/*.json > ../all28.log
cmp ../all28.log results/v326_all.log
python3 -B ../v326/code/distance.py examples/*.json > ../examples28.log
cmp ../examples28.log results/v326.log
~~~

The solver and this study share finite input tables. The v3.26 ZIP used for the comparison has SHA-256 d63f118e659fd3a51c6d0f6ec60bf6c26a8b3be3df44a2b0defcf1949b6bb681. The logs compare optima. Replaying a route alone gives an upper bound. The enlarged-graph potentials supply the matching lower bound for Theorem 3.
