# Generative Structural Theory v3.26
## Exact Rewrite Distance by Searching at Most Two of 65 Records

Preprint · Koji Okino · SD Lab LLC · 13 December 2026  
DOI 10.5281/zenodo.25125078 · ORCID 0009-0003-9273-9813

Theorem 2 gives an exact search for a pair of saturated reduction histories in a single fixed ideal. The search retains at most positions 6 and 7. All other positions contribute event order and cut data. Theorem 3 gives a closed formula when all intervals are graded. Theorem 4 concerns a different, simpler bound for a single nongraded retained interval. That bound can fail, even though Theorem 2 still applies.

The English preprint is GST_v3.26_EN.pdf. Build paper.tex with Tectonic in a separate directory. The three figures are drawn in the source. PROOF_ja.md gives the Japanese proof. REVIEW.md lists verification questions. ZENODO.md contains the registration text. The numerical checks share finite inputs. Independent scientific verification is pending.

## What changed in the release

The four theorems, finite inputs and original numerical certificates are unchanged. Sections 3–5 expand the cut update, stopping rule and shortest-walk argument. Section 7 counts substitutions on position 6. Section 8 gives the order of the three events explicitly. It also treats the pair after removing the third event. Sections 9–10 give a direct full-history check and a replayable shortest route for each of the 1,520 witnesses. The five example JSON files retain their original names.

## Reproduce from a clean extraction

Use Linux or WSL with Bash, Python 3.10 or newer, and assertions enabled. The code uses the Python standard library and sets an address-space limit of 27,500,000,000 bytes. No compilation, network connection or earlier archive is needed for these commands. Keep all new outputs outside the extracted folder.

~~~bash
sha256sum -c --quiet SHA256SUMS.txt
bash run.sh proofs > ../proofs.log
cmp results/proofs.log ../proofs.log
bash run.sh > ../full.log
cmp results/full.log ../full.log
python3 -B code/records.py
~~~

The full run includes all tests in the proofs run, followed by the matrix and full-history distance checks. Only a deliberate invocation of the relevant builders with --write replaces generated data. The standard runs compare existing files. Individual execution records include elapsed time, peak child RSS and log hashes. Time and peak memory depend on the machine.

## Calculate one distance

~~~bash
python3 -B code/distance.py examples/detour.json
python3 -B code/distance.py examples/two_marks.json
python3 -B code/distance.py examples/two_records.json
python3 -B code/distance.py examples/diamond.json examples/graded.json
~~~

Expected distances in the order above are 12, 16, 21, 3 and 12. Each query supplies the following fields.

- ideal selects I, II or III. The code uses zero-based positions. Omitted positions stay at their source vertices.
- digits maps variable row numbers to choices. Every omitted digit is zero.
- intervals maps each included position to [upper vertex, lower vertex, initial path index, final path index]. Indices start at zero in lexicographic order on complete vertex sequences.
- first and second are lists of position numbers. Successive occurrences consume successive steps of the chosen path. The multiplicity of a position can change if its path length changes.

For example, the query in examples/detour.json inserts the three steps of position 2 at cut 1 of path 0 and cut 3 of path 9 at position 6. To list these local paths, run

~~~bash
PYTHONPATH=code python3 -B -c 'from base import paths; print(list(enumerate(paths(571,542))))'
~~~

The output decomposes one optimum into inversions, retained_moves and crossings. The retained moves include any swaps between the retained records. The field processed counts expanded search labels. It can depend on exploration order. The solver uses Theorem 2 even when a simpler formula applies. It keeps every E and N interval. The further optional reduction of matching paths in Section 4 is unnecessary for correctness.

The solver can face very large searches on longer inputs. The limit applies to every supplied run. No claim is made that every possible user query finishes under this limit.

## Inputs and verification methods

- data/vertices.json, bridges.json, catalogue.json and sources.json are byte copies of the files with those names in the data directory of GST v3.25. data/caps.json is the v3.18 table of upper bounds. Its rows 7 and 4 recover vertices 583 and 478. All five input digests are in data/sources_sha256.json.
- code/base.py constructs covers by strict inclusion, checks the stored covers, enumerates local paths, reads rule choices and implements the matrix update. code/classify.py tests all local intervals against down-set orders and compares both directed move sets. The table of products in results/classification.json counts endpoint choices within each source. Counts across ideals may overlap.
- code/walks.py writes or verifies results/trees.json. The element parents[p][q] is the predecessor of q in the tree rooted at p, with -1 at the root. A second test follows the trees and updates each row by clearing internal entries, then passing from left to right and back.
- The same program uses shortest predecessor chains in a graph augmented by the minimum visited length. results/boundary.json covers all nongraded intervals through height four and the three taller ones below 584. Each failed triple is [initial path, final path, minimum length] in its interval and setting. This test uses every necessary shortest walk until a witness is found.
- code/gaps.py covers the failing walks by one or two marked cut pairs. In results/gaps.json each row gives endpoints, digits, p, q, the minimum number of selected marks, all cut pairs including padding, and the lower and attained costs before adding K. The stored lower and attained costs differ by one. code/check_gaps.py constructs actual inputs in ideal III, computes K and verifies the exact residual cost by the unrestricted search.
- code/details.py verifies the worked examples. code/direct.py constructs separate complete graphs from step triples. It evaluates 6,350,400 ordered inputs under each of two settings in the graded test. These are 12,700,800 comparisons counted with settings. The smaller examples are single-source BFS checks. The proofs and these tests share the input dictionary.
- The search in code/distance.py uses breadth-first order and compares each matrix with all earlier labels at the same retained history. Rows for unoccupied initial cuts are omitted. A terminal label can be expanded again, allowing detours. No fixed length limit on walks is imposed.

## Replay a full-history route

Run `python3 -B code/full_words.py` after extraction. This repeats the A* searches and replays all 29,048 moves. The input placements come from code/check_gaps.py. The search uses the legal step triples from code/direct.py. It does not call the retained search or use a predicted distance as a bound. Section 10 proves admissibility of the estimate. The check concerns one pair per class, without exhaustive traversal of each graph.

The rows in results/routes.json are in the same order as results/gaps.json. Each row is [K, distance, route]. The distance includes K. To step through the first route or a row of your choice, set n to a zero-based row index in this example.

~~~bash
PYTHONPATH=code python3 -B - <<'PYTHON'
from base import book, load
from check_gaps import realize
from direct import moves, word
n = 0
row = load('results/gaps.json')[n]
obj = realize(*row[:6])
K, distance, route = load('results/routes.json')[n]
rules = book({int(r): d for r, d in obj['digits'].items()})
w = word(obj, 0)
print(w)
for i in route:
    w = list(moves(w, rules))[i]
    print(w)
assert w == word(obj, 1)
assert distance == len(route) == K + row[-1] == K + row[-2] + 1
PYTHON
~~~

Each route entry indexes the moves generated for the current word, starting at zero. The generator scans from left to right. At each step it first offers a swap with the previous step if their positions differ. It then offers substitutions beginning at the current step in increasing order of block length.

## Optional provenance comparison and readback

Supply the exact v3.25 ZIP and standalone English PDF to check all 39 inherited manifest entries and the four files used here. The optional third argument is the v3.24 ZIP. It provides archived copies of the v3.18 caps and a source-I example for the 65-position cross-check.

~~~bash
python3 -B code/inputs.py /path/to/GST_v3.25.zip /path/to/GST_v3.25_EN.pdf /path/to/GST_v3.24.zip
~~~

To repeat the complete readback check, pass the standalone v3.26 PDF followed by those three inputs. This repeats all three logs and compares the enclosed PDF with the separate copy. The payload digest covers sorted SHA-256 lines except the readback record and the final manifest. The manifest covers the readback record as well.

~~~bash
python3 -B code/readback.py ../GST_v3.26_EN.pdf /path/to/GST_v3.25.zip /path/to/GST_v3.25_EN.pdf /path/to/GST_v3.24.zip > ../readback.json
cmp results/readback.json ../readback.json
~~~
