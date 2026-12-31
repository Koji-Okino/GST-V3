# Generative Structural Theory v3.25
## The Cost of Reordering Identical Local Histories

Preprint · 13 December 2026 · Koji Okino · SD Lab LLC  
ORCID 0009-0003-9273-9813 · DOI 10.5281/zenodo.25125069

The focal interval is 584 to 443 in ideal II. Proposition 1 computes a two-block distance for a fixed graded background. Theorem 2 computes individual distances for arbitrary shuffles when the background paths agree record by record and each background interval is graded. Theorem 3 allows different paths and nongraded intervals when each position is contiguous in each input. Theorem 4 classifies and counts all maximizing shuffles under the assumptions of Theorem 2. Theorem 5 characterizes when the full diameter can be attained with all local projections identical. Section 9 counts those ordered pairs, summed over admissible background endpoint choices for a fixed rule system.

The English preprint GST_v3.25_EN.pdf has 11 pages. The archive includes its source paper.tex, the Japanese proof PROOF_ja.md, a verification checklist REVIEW.md and registration text ZENODO.md. To build the source with Tectonic, copy paper.tex into a separate build folder and run tectonic paper.tex there. All three figures are inline vector drawings. The proofs rely directly on the product model (v3.18), the reversible rules (v3.20) and the diameter data and common cut construction (v3.24). Independent scientific verification is pending.

## Reproduce the calculations

Use Linux or WSL with Bash and Python 3.10 or later. The full run needs a C++17 compiler (g++ by default, or set CXX to a compiler command name) and an executable temporary directory. The calculations in this section run offline using only the supplied data. Python and the compiler process inherit an address-space ceiling of 27,500,000,000 bytes. Run with assertions enabled from a clean extraction. Write new log files outside the extraction.

~~~bash
sha256sum -c --quiet SHA256SUMS.txt
bash run.sh proofs > ../proofs.log
cmp results/proofs.log ../proofs.log
bash run.sh > ../replayed.log
cmp results/replay.log ../replayed.log
python3 -B code/records.py
~~~

The proofs mode rebuilds the two focal graphs, all 298 witnesses and all 18,130 cost entries. It checks the graded heights, the closed forms, the filtered cover distances, the maximizing cut sets and both counts of the chain backgrounds and ordered pairs. Full mode adds two explicit history-graph programs. The measured time and peak child RSS of one full run are in results/replay.json. These measurements depend on the host. The PDF comparison in results/pdf_check.json concerns the supplied copy and the source build. Metadata can change the PDF bytes without changing a rendering. URI targets were inspected as strings.

## Compare the v3.24 release

The input release has 338 files. All 337 manifest entries, the identical standalone English PDF, and all five inputs were checked against the release. The record is results/release.json. The release ZIP and PDF are external to this archive. To repeat the comparison with those files, run

~~~bash
python3 -B code/release.py /path/to/GST_v3.24.zip /path/to/GST_v3.24_EN.pdf
~~~

## Repeat the readback check

The following optional check uses the standalone v3.25 PDF and both files from v3.24. From a clean extraction, give the paths to these three files in that order. Write the output outside the extraction.

~~~bash
python3 -B code/readback.py ../GST_v3.25_EN.pdf /path/to/GST_v3.24.zip /path/to/GST_v3.24_EN.pdf > ../readback.json
cmp results/readback.json ../readback.json
~~~

The script compares the two copies of the English PDF, runs the v3.24 comparison and both calculation modes, and compares all three outputs byte for byte with the supplied logs. The record in results/readback.json identifies the 38 files used in the check. Its index digest covers sorted SHA-256 lines in the format of SHA256SUMS.txt, excluding the record itself and the manifest. The manifest covers all 39 other files, including the record. The complete ZIP contains 40 files. Times and memory use are recorded separately so the readback check can be repeated on a different host.

## Queries

Each dot represents one focal step. An ASCII letter stands for one background position. Repeated equal letters denote successive ordinals of that position. Both input words must have the same multiplicity of every letter. The three leading arguments are the digit in row 767 and the two focal path indices. Indices start at 0. The three examples have distances 62, 53 and 54. All use the same nine background steps.

~~~bash
python3 -B code/query.py 1 0 0 abcdefghi....... .......abcdefghi
python3 -B code/query.py 1 0 0 abcdefghi....... ......abcdefghi.
python3 -B code/query.py 1 0 0 .abcdefghi...... .......abcdefghi
python3 -B code/blocks.py data/blocks.json
~~~

For the block command, the JSON file lists position blocks in their first order. Each tuple gives upper vertex, lower vertex, initial path index and final path index. Paths are sorted lexicographically as complete vertex sequences. The order field is the target permutation of zero-based block indices. A digit omitted from the digits object defaults to 0. The example sets only row 767 to 1. The solver returns distance 23, the minimizing lengths 7 and 3, and substitution costs for all feasible local minima. Its running time includes a Cartesian product of the local length options.

The caller supplies legitimate factors. The query utilities do not certify that the chosen positions coexist below a GST source. In particular, the letter syntax does not check grading or equality of the input projections. For an explicit realization of the nine-letter examples in ideal II take positions 2, 3, 9, 12, 14, 15, 16, 17 and 18 in that order. Their lower vertices are 432, 36, 469, 28, 286, 144, 44, 407 and 283, respectively, with upper vertices at the source. The remaining background positions are fixed.

To count ordered maximizing pairs with prescribed projections, supply the digit, focal path indices and background lengths. This uses Theorem 4 and reports the maximum, the number of pairs and the three route counts. A short input belongs to class S by definition.

~~~bash
python3 -B code/extremes.py 1 0 0 1 1 1 1 1 1 1 1 1
python3 -B code/query.py 1 0 0 abcdefghi....... .......ihgfedcba
~~~

Here the maximum is 98 and there are 10,160,640 ordered pairs. The last query exhibits one such pair with all 36 cross-position background orders reversed. For the same order on both sides the first query above gives 62.

## Evidence and scope

- data/input.json names the original ZIP and the five input members. Their copies are byte-identical. The remaining data files are the local walk certificates, one block query and the counts in data/extremes.json.
- code/model.py derives cover relations by proper set inclusion and applies each selected rule in all contiguous local contexts. The rule catalogue and the product description are inherited assumptions. No fresh reconstruction of the original minimum covers is claimed.
- code/certify.py constructs the walks by breadth-first search and evaluates the cut recurrence. code/verify.py runs a separate shortest-path check in a layered graph, then evaluates 94 block comparisons and 2,256 split placements by formula for heights 0 through 46.
- code/direct.py and code/explicit.cpp enumerate explicit histories, construct adjacent swaps and contiguous substitutions, and run breadth-first search with a flag for a six-step focal visit. They compare all eligible ordered endpoints for single chains of lengths 0 through 4 and for positions 2 and 3 with intervals 441 to 438 and 273 to 36. Intermediate projections can change. The 62,838,682 pairs yield 100,457,060 available class distances. The 1,200 groups are indexed by the row digit, the background family and the ordered pair of focal paths (2 × 6 × 100). Five single-chain families give 1,000 groups. The two-position family gives 200 groups. In each of those 200 groups, the two choices of common path at position 2 double the pair count and each route count. The maximum distance and the number of groups stay the same. A separate 768 packed pairs cover heights 5 through 10. The auxiliary chains are abstract tests. A nongraded example gives 23 on 27,552 vertices.
- code/blocks.py checks the length-filtered graph condition on the entire dictionary. code/block_search.py runs ordinary breadth-first searches on two-factor history graphs. Two choices on the interval 584 to 443 paired with 349 to 299 give 40,000 block comparisons. The interval 571 to 443 paired with 273 to 36 gives 301,088 under the all-zero system. These tests may overlap the examples above and must not be added to produce a count of distinct history pairs.
- code/extremes.py checks 298 maximum cut sets, 9,400 maximum values and 94 diagonal lists. It counts chain intervals by enumerating saturated paths. code/recount.py uses comparability within intervals and iterates over suffix lengths for 276 multisets. The two methods agree on all 56 height rows. Zero-length intervals may be chosen at different vertices. No factor is applied for the number of possible rule systems.
- code/records.py checks the evidence files, numerical tables, metadata, reference list and SHA-256 manifest. The PDF checks compare the text and every page rendered at 144 dpi across two builds and the distributed PDF. Timing and PDF rendering are distinct from the mathematical checks.
- All tests use shared finite inputs. The scope is a reversible rewrite metric. The work makes no claim about the origin of physical time or spatial geometry.
