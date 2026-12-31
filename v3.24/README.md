# GST v3.24 · Identical Local Paths at Maximum Rewrite Distance

Preprint · Koji Okino · SD Lab LLC · 13 December 2026  
DOI 10.5281/zenodo.25125048 · ORCID 0009-0003-9273-9813

In ideal II, choose digit 1 in row 767. At every background height from 8 through 46, every diametral pair for the focal interval from 584 to 443 uses path 0 twice. The local distance between those projections is zero. Theorem 1 determines the conditional maximum for every pair of projections. Theorem 5 explains when a shortest transformation must leave the seven-step paths. Theorem 6 extends the two comparison thresholds to all backgrounds in the specified source ideals.

The English preprint GST_v3.24_EN.pdf has 11 pages and three figures. The source is paper.tex. The Japanese proof is PROOF_ja.md. The verification checklist is in REVIEW.md and the release metadata are in ZENODO.md. The calculations share finite inputs. Independent scientific verification is pending.

## Reproduce the height-nine example

Use digit 1 only in row 767 and zero in every other variable row. Use source II as upper endpoint. At positions 2, 3, 6 and 7 use the intervals 441 to 432, 273 to 36, 584 to 443 and 383 to 302. Keep every other position fixed at its source vertex. Take path 0 on both sides at position 6. Insert the other moving positions in paths 164 and 284 at position 7, after steps 1 and 6 respectively. Their cut vertices 381 and 356 are seven cover edges apart. Their local distance is 17. The background term is 7 × 2 + 1 + 17 = 32.

In the first insertion the two graded steps occur in position order 2, 3. Place the first a of these steps before path 0 and the others after its first step. In the second insertion put path 0 before the graded steps in position order 3, 2.

| a | Keep seven steps | Visit six steps | Distance | Attains diameter |
|---:|---:|---:|---:|---|
| 2 | 95 | 94 | 94 | Yes |
| 1 | 94 | 94 | 94 | Yes |
| 0 | 93 | 94 | 93 | No |

The six sequences in data/height9.json attain the two class minima. Section 7 proves the lower bounds. The additional projection check described in Section 10 computes them for this example. Each step is a triple of position, source vertex and target vertex. A swap gives its zero-based offset. A substitution gives its offset, position, rule row, old vertex sequence and new sequence. Replay validates the contiguous block, rule, final history and length behavior. Figure 3 subtracts 32 from the first two rows. Changing only the focal lower endpoint to 447 gives diameter 99.

~~~bash
python3 -B validation/example.py
python3 -B validation/bounds.py
python3 -B code/compare.py II 1 9 --pair 0 0 --Fstar 32
python3 -B code/compare.py II 0 46
python3 -B code/compare.py III 000000010 3
~~~

The lookup uses only Python. Heights run from 0 through 46 in II and 0 through 41 in III. In II supply the digit in row 767. An optional pair gives two focal path indices from 0 to 9. The conditional result is the maximum across all allowed interleavings and background projections. The signed gap is D(447) minus D(443). In either ideal the sign compares 443 to its competitor. In III the nine digits in order are for rows 626, 631, 689, 705, 718, 725, 736, 745 and 756, with radices 4, 4, 4, 4, 2, 2, 2, 2 and 4. Preserve leading zeros. Only the sign, threshold and competitor formula are given in III.

The optional Fstar argument adds the supplied nonnegative common term to the reported offsets. The caller determines this value for the actual background and rules. The utility does not check its realizability. Use the sum of pairwise products of the background heights plus the sum of the largest local distances between full-length inputs. Intermediates may be shorter. In some intervals at position 7, substituting the unrestricted local diameter overcounts by one.

## Reproduce the proofs

From a clean extraction on Linux or WSL use Bash, Python 3.10 or later with assertions enabled and an executable temporary directory. The extra graph checks and the two inherited suites need a C++17 compiler such as g++. Inherited calculations use GMP development libraries and a population-count builtin. Full mode also needs NumPy. The confirmation commands use no network access. Use -B to avoid bytecode files in the checked tree.

~~~bash
bash run.sh local
bash run.sh
bash run.sh full
python3 -B validation/direct.py
python3 -B validation/two_chains.py
python3 -B validation/position.py
python3 -B validation/example.py
python3 -B validation/bounds.py
python3 -B parent/validation/masks.py
python3 -B validation/document.py
python3 -B validation/description.py
python3 -B validation/records.py
sha256sum -c SHA256SUMS.txt
~~~

Local mode verifies the inherited file set and computes the new results assuming the inherited local model and v3.23 comparison results. Default mode also runs the parent default suite. Full mode runs the parent full suite, including the earlier reconstructions. The six graph and example checks below the shell modes run separately. The previous archive can be compared directly with python3 -B code/check_parent.py /path/to/GST_v3.23.zip. The 280 computational files under parent retain their original bytes. Older document utilities refer to their own releases.

All three modes and six separate calculations were executed during preparation. The logs capture standard output. The measured wall times and largest child peak resident set sizes are host-specific. The per-process address-space ceiling was 27,500,000,000 bytes. Some runs overlapped.

| Run | Seconds | Child peak RSS in bytes |
|---|---:|---:|
| Local | 13.525 | 78,249,984 |
| Default | 162.286 | 177,872,896 |
| Full | 706.213 | 517,636,096 |
| Explicit shuffles | 6.901 | 101,117,952 |
| Two fixed chains | 37.848 | 102,735,872 |
| Position 7 by assignment | 23.706 | 97,652,736 |
| Height-nine example | 0.295 | 13,434,880 |
| Height-nine lower bounds | 4.975 | 116,326,400 |
| Inherited III assignment sets | 5.117 | 33,755,136 |

The parent output in the default and full logs agrees byte for byte with the corresponding v3.23 logs. To rerun the nine calculations and compare their output with the records, use python3 -B validation/records.py --replay. The document and registration checks are included in that option. To compare a copy of the description use python3 -B validation/description.py copy.txt with only those five paragraphs in UTF-8. Extra whitespace is ignored.

## Where to inspect the evidence

- data/focal.json contains the ten paths in lexicographic order, the cover-distance potential, the two local graphs, 58 walks and their cost vectors, 110 records with the two distances and a common terminal, and all height ranges with ties retained. Path and walk indices start at zero. The two walk indices in each record refer to the list for its digit.
- code/proof.py rebuilds the focal certificates and both full and reduced background polynomials. It also checks the competitors. code/seventh.py computes the three maxima of Section 9 together by propagating assignment sets. The tables in data/position7.json count interval and assignment pairs. Each triple is the local diameter, the maximum between long inputs and the number of assignments with those values.
- data/backgrounds.json counts endpoint choices by height. The added field counts backgrounds outside the two old families. Its values are all in the uniformly strict range. The two additional fields for II count backgrounds from heights eight and nine onward for digit 1.
- validation/check.py derives edges by matching rule sides on paths reconstructed from cell inclusion. A flag tracks short visits and a forward calculation checks the vectors. Evaluating the polynomials at a base larger than their coefficient sum permits another check by digit extraction. The utility is tested in 5,170 conditional cases in II and 688,128 comparisons against the inherited census in III.
- validation/direct.py and validation/shuffles.cpp build two-position graphs explicitly. Single-chain tests cover every ordered pair through height four. At heights eight and nine, the 19 placement tests use a single chain as an auxiliary model. The 1,980 further tests use witnesses for 349 to 299, both choices at the focal position and all 18 assignments of the second position.
- validation/two_chains.py and validation/two_chains.cpp give a supplemental three-position test. Alongside the focal path, take two distinguishable fixed chains of lengths (1,1), (1,2), (1,3) or (2,2). All ordered pairs of histories are searched for each digit. The 440 conditional maxima from 921,301,920 distances agree with Theorem 1 using the product of chain lengths as the common term. These are auxiliary tests, separate from the 550 one-chain checks and the GST background counts.
- validation/bounds.py and validation/swaps.cpp check lower bounds for the six height-nine traces with a separate search. Deleting other steps preserves each retained substitution or exchange. Single-position projections charge rewrites at positions 6, 7, 2, 3 in that order. The second set of searches charges only exchanges for the six pairs (6,7), (6,2), (6,3), (7,2), (7,3), (2,3). A zero-cost rewrite is queued at the front and a unit-cost exchange at the back. Short visits at position 6 are forbidden in the long case. In the short case they are required in the single-position search and optional in the exchange searches. The resulting lower bounds count disjoint categories of moves. Their sum matches each corresponding trace length. This tests the example without relying on the distance potential.
- validation/position.py and validation/position.cpp rebuild each seventh-position graph one assignment at a time. A bit now denotes a source path. The test checks equality of the restricted maxima within each assignment and compares each interval histogram to the recorded table. This check and the main program use distinct implementations with common input data.
- parent/data/census.txt contains the 16,384 comparison words in III. The parent verification covers the 68 uniform certificates and all small-height cases. The separate parent/validation/masks.py repeats the III assignment-set checks. The current extension needs the 68 certificates only for full-length inputs.
- validation/document.py compares all six mathematical tables, selected figure values, references and metadata. validation/records.py checks run records, the PDF digest and the manifest. The source builds with Tectonic. Build outside the manifest tree. The distributed PDF includes provenance metadata. Its text and 144 dpi rendering were compared page by page with a second build. Link targets were checked as strings. The supplied DOI does not imply that the record has been deposited or that it resolves online.
