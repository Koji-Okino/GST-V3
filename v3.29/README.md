# GST v3.29 · Final release

**One Pair of Histories Attains the Maximum Rewrite Gap in Every Rule System**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149677

Read the English PDF or PROOF_ja.md first. Section numbers agree. The scope is one retained nongraded interval in the three GST ideals. All positions, rule rows, options, paths and cuts use zero-based indices. Local paths are ordered lexicographically by vertex sequence, with length measured in steps. A pair and its reversal count once.

The final release clarifies the subtraction in the one-mark paragraph of Section 6. The five theorems, lemma, finite inputs, upper certificate and score array are unchanged. RELEASE.md records the response to review record 43 and the new release checks. The nine-row calculation below is a newly executed supplementary comparison; it is not a recovered record of the calculation mentioned in the draft handoff.

## Look up a system

Use Linux or WSL, Bash and CPython 3.10 or later with assertions enabled. Tested with Python 3.12 and GCC 14. A six-digit word gives the choices in rows 626, 689, 725, 736, 745, 756, in this order. Their radices are 4, 4, 2, 2, 2, 4. Leading zeroes matter. The remaining 17 variable rows are free.

~~~bash
python3 -B code/query.py 000000 --pair 497 2 139
python3 -B code/query.py 000000 --pair 497 2 138
python3 -B code/query.py 000100 --list
python3 -B code/query.py 100002
~~~

The first command gives the system maximum 41 and 252 eligible pairs. For the displayed histories it gives r5 = 11, L = 534 and d = 575. The second command gives 39 for that local pair. The third setting keeps 41 and has 504 eligible pairs. The fourth has maximum 43 and 60 eligible pairs. Arguments to --pair are the endpoint v of the interval from 571, then p and q. This option covers the five intervals in Section 4. A return value of maximum_at_most gives only an upper bound. The marks in an exact answer use the returned order of the paths.

## Reproduce from the extracted folder

Keep outputs outside the extraction, which has a complete file manifest. Use GNU coreutils and a C++17 compiler accessible as g++ or set CXX to the compiler executable. Python's resource module sets a 27,500,000,000-byte address-space ceiling for each process and its children. The main checks require no network, third-party Python modules or earlier releases. The C++ code uses assertions. Keep them enabled.

~~~bash
set -e
sha256sum --quiet -c SHA256SUMS.txt
python3 -B code/records.py
bash run.sh > ../check29.log
cmp ../check29.log results/check.log
bash run.sh --rebuild > ../rebuild29.log
cmp ../rebuild29.log results/rebuild.log
~~~

The first run verifies the supplied walks. The second also rebuilds the entire uncompressed stream and compares it byte for byte. Both regenerate the model, candidate list, scores, classifications, histories and move log in a temporary directory. The test of the upper bound works for any valid supplied walks and does not depend on the search strategy. The C++ verifier and generator share the input model and case order, with separate crossing updates. Timing and maximum child RSS in results/*.json refer to the recorded runs. RSS is a per-child high-water mark.

## Additional comparisons

To repeat the endpoint checks at all thirteen integer splits directly, use NumPy and SciPy. This optional program builds an explicit sparse graph from the union model. The main verification uses endpoint potentials and affine interpolation.

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B code/all_splits.py > ../splits29.log
cmp ../splits29.log results/all_splits.log
~~~

The full local graphs involve nine variable rows: 626, 631, 689, 705, 718, 725, 736, 745 and 756. The following additional check selects all 16,384 settings on the full graphs, applies the minimum-level restriction during breadth-first traversal, and compares 41,730,048 scores with the six-row array. It uses the same finite inputs and graph builder as the main checks. It is supplementary to the six-row sufficiency proof, not independent scientific verification.

~~~bash
python3 -B code/nine_rows.py > ../nine29.log
cmp ../nine29.log results/nine_rows.log
~~~

To record elapsed time, maximum child RSS and a log digest, wrap one command with `python3 -B code/measure.py ../run29 COMMAND ARG...`. The wrapper writes `../run29.log` and `../run29.json`. Timing varies by machine. It sets the same address-space limit before running the command.

For the origin and readback check put the standalone final PDF and the two final GST v3.28 files one level above the extraction. The script repeats both main runs and the nine-row check, comparing four logs including origin. Change the three paths if needed.

~~~bash
python3 -B code/readback.py ../GST_v3.29_EN.pdf ../GST_v3.28.zip ../GST_v3.28_EN.pdf > ../again29.json
cmp ../again29.json results/readback.json
~~~

The payload digest covers the SHA-256 lines in sorted filename order with LF endings. It excludes the receipt and the manifest to avoid self-reference. The manifest includes the receipt and excludes only itself. The origin check uses the previous files solely as data.

The usual runs compare every stored GST v3.26 solver result to the new calculations. To run the older solver again, extract the final GST v3.26 package to ../v326 and use a fresh output directory for the inputs.

~~~bash
export LC_ALL=C PYTHONHASHSEED=0
python3 -B code/export.py ../inputs29
prlimit --as=27500000000:27500000000 python3 -B ../v326/code/distance.py ../inputs29/*.json > ../old29.log
cmp ../old29.log results/v326.log
~~~

These 260 solver comparisons use zero digits. The proof for arbitrary digits uses the common walk, the relaxed two-cut graph and the score calculation. All comparisons here share input data. Independent scientific verification remains open.

## File map

- paper.tex is the English source including all figures. The PDF can be typeset in a separate directory with pdfLaTeX (two passes) or Tectonic and the required TeX packages. The final build used pdfLaTeX with SOURCE_DATE_EPOCH=1797206400. Compare rendered pages and text when PDF containers differ. ZENODO.md gives the proposed metadata and REVIEW.md gives the review questions and supplement-01 handoff.
- data/vertices.json, sources.json, caps.json, bridges.json and catalogue.json are unchanged from GST v3.28. Their digests and those of the previous ZIP and PDF are in data/origin.json. code/base.py reconstructs the inclusion graph and paths. code/floors.py computes crossing minima. code/model.py produces the input shared by the two C++ programs.
- data/upper.zlib expands to 8,351,101 bytes with SHA-256 95b3f875932a8f9a6c3b4c1365df6975167c2b8505bd6a41827333c0502359d5. The unsigned byte stream has no header. Visit nongraded intervals in increasing (u,v), then increasing p, q at least p, and increasing distinct levels h up to the shorter input length. A byte 0 sends a case to the next calculation. Otherwise the byte is a count from 1 to 3. Each walk has a positive weight byte, an edge-count byte and that many outgoing edge indices, ordered by destination at the current path. Start every walk at p. End at q. Weight sum is at most 7. See code/model.hpp, generate.cpp and verify.cpp.
- results/model.json reports the capacity and rule checks. The last array per variable row gives the connector surcharges before adding one. results/upper.csv covers all 89 intervals. results/candidates.csv has the remaining 2,547 cases in increasing (v,p,q), including h, the relaxed substitution minimum rho, t, i, j and the common walk.
- code/cuts.py and hard.py check the one- and two-cut costs. results/cuts.json includes the record sets and the inversion count and distance of each example. code/routes.py and export.py specify the full histories. In results/moves.json an integer k swaps steps k and k+1. A pair [k,n] substitutes n contiguous steps starting at k. Apply to examples/universal.json. Its empty digits object selects the all-zero system for the external solver. Its displayed walk uses only single-option rules.
- results/scores.bin is a headerless array of unsigned bytes with 512 rows in lexicographic six-digit order and 2,547 columns in candidates.csv order. Entry S = 41 + t − r at level H−1. The row maximum is the global answer. A score below 39 does not determine the maximum on its own local pair. results/settings.csv lists the maximum, r5 and L for the fixed example, number of eligible pairs and set identifier. Read digits as text. Equal set identifiers mean equal membership across all columns. results/spectrum.json summarizes these sets. code/spectrum.py computes the graph distances before comparing the lookup table.
- code/audit.py and records.py compare the stored data, examples and selected statements. results/pdf_check.json records the typesetting checks, with DOI strings checked locally. results/origin.log, check.log and rebuild.log have corresponding measurement files. code/readback.py verifies the receipt.
- code/nine_rows.py and nine_rows.cpp run the full nine-row comparison. results/nine_rows.log and nine_rows.json record its output and resources. results/all_splits.json and v326.json record the direct split and older-solver runs repeated for this release. results/release.json records source identities and the unchanged files. Measurement JSON files contain the actual command arguments used in this workspace; use the portable commands above when reproducing elsewhere.
