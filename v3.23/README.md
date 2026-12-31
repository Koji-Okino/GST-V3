# GST v3.23 · Sharp Background Thresholds for Rewrite Diameters

Preprint · Koji Okino · SD Lab LLC · 13 December 2026  
DOI 10.5281/zenodo.25124194 · ORCID 0009-0003-9273-9813

Within the two background families defined in Section 1, the least heights guaranteeing a smaller diameter at vertex 443 under every minimum rule system are 3 in II and 4 in III. The competing lower vertices are 447 and 448, respectively. In III, each of the nine local digits can change the first height with a strict advantage. The six possible patterns appear in Theorem 4.

The English preprint `GST_v3.23_EN.pdf` has 11 pages and two figures. Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`. See `REVIEW.md` for the verification checklist and `ZENODO.md` for the release metadata. The preparation checks share finite inputs. Independent scientific verification is pending.

At position 6 the two local diameters in II are equal for digit zero and unequal for digit one. In III they tie in 472 assignments and differ in 15,912. The strict product inequality at or above the uniform threshold includes both cases. In a split background, height counts the maximum length at each background position. A particular history can have fewer steps.

## Compare two endpoints

Run the following commands from the extracted root. The lookup requires only Python. The first two cases differ only at row 745. At height three the first gives a strict inequality and the second a tie. The third example gives a tie in ideal II.

~~~bash
python3 -B code/compare.py III 000000000 3
python3 -B code/compare.py III 000000010 3
python3 -B code/compare.py II 1 2
~~~

Use one digit for II, the choice at row 767. For III use the nine digits in row order 626, 631, 689, 705, 718, 725, 736, 745, 756 with respective radices 4, 4, 4, 4, 2, 2, 2, 2, 4. Keep leading zeroes. Valid heights are 0 through 46 in II and 0 through 41 in III. The result gives the comparison and the competitor's diameter minus F. The comparison is the same for every graded or split background at the given height. A split background starts at height seven. F depends on the actual background and the rule choices. At a strict inequality the lookup makes no assertion about the exact gap.

## Reproduce the proofs

Use Linux or WSL, Bash, Python 3.10 or later with assertions enabled, a C++17 compiler compatible with g++ and an executable temporary directory. The inherited default and full calculations also need the GMP development libraries and population-count builtin. Full mode needs NumPy. Use `-B` to avoid adding bytecode to the checked tree. No network access is required.

Choose one of the three run modes. The remaining commands check records, documents and hashes separately.

~~~bash
bash run.sh local
bash run.sh
bash run.sh full
python3 -B validation/masks.py
python3 -B validation/document.py
python3 -B validation/description.py
python3 -B validation/records.py
sha256sum -c SHA256SUMS.txt
~~~

Local mode verifies the inherited file set, assumes the v3.22 local diameter table, and checks all new mathematical obligations. Default mode also runs the inherited default suite, including the local scan. Full mode uses the inherited full suite. Results from these three runs are stored in results. To compare the original v3.22 archive directly, run `python3 -B code/check_parent.py /path/to/GST_v3.22.zip`. Its 269 computational files are retained unchanged under parent. Older document-only checks there belong to the respective older archives. The current document checks run from validation in this root.

The saved logs record standard output. The additional row in the table is a separate check and is outside the three shell modes. Times are wall seconds and memory is the highest child peak RSS in bytes reported by the Linux process accounting interface. The computation runs used a per-process address-space ceiling of 27,500,000,000 bytes. Some jobs ran concurrently. These measurements are specific to the build host.

| Run | Seconds | Child peak RSS in bytes |
|---|---:|---:|
| Local | 25.419 | 94,044,160 |
| Default | 133.509 | 178,147,328 |
| Full | 661.856 | 517,595,136 |
| Assignment sets (masks.py) | 4.366 | 33,722,368 |

The current default and full logs contain the matching v3.22 replay and full logs verbatim between the new inheritance check and the new proof output. Use `python3 -B validation/records.py --replay` to rerun all three modes and the assignment-set and document checks, comparing complete output streams with the archive. The release output for each shell mode also matches the corresponding input log byte for byte. To test a copy of the five Description paragraphs use `python3 -B validation/description.py copy.txt` with a UTF-8 file containing only those paragraphs. It ignores extra whitespace and checks every paragraph against its frozen digest.

## Proof data

- data/sources.json gives the source vertex lists. The order of paths within each local interval is lexicographic, with all lengths together. All indices start at zero.
- data/plans.json contains 258 certificate entries by target height. There are 196 different pairs of plans after grouping entries with identical paths, cuts, rule choices and costs. Exactly 62 pairs occur at both heights three and four. The 1,032 walks and 8,982 moves count all entries with multiplicity. Each entry specifies an ideal, an ordered pair of path indices, the required variable row choices, and two plans. Each plan consists of a terminal cut and two lists of path indices leading to the same terminal path. The two plans have combined local cost C and coefficient H in Corollary 3. The fields m and batch indicate the original search, while an applicable certificate may prove more than one bound. No external optimizer is needed.
- data/census.txt contains 16,384 rows in mixed-radix order with the last digit varying fastest. Each row gives a nine-character assignment, the local diameter, three groups of five integers for heights 1, 2 and 3, the comparison signs at heights 0, 1, 2, 3 and 4 or above, and the first strict height. Each group is p k q l distance. A group of -1 -1 -1 -1 0 is a request for a strict upper bound at height 2 or 3. It does not encode a zero distance.
- code/verify.py checks walks and costs, builds coverage masks and verifies the II marked computations. For III, code/marked.cpp checks 35,936 lower witnesses, 118,750 balanced cases and every relevant mixed-length pair. The bucket search has positive integer weights at most three. Its horizon of 44 is sufficient for the asserted upper bounds and witnesses. If the target is farther away the check fails.
- validation/crosscheck.py reconstructs downward covers by strict cell-set inclusion without importing the inherited programs. It checks the cut maps of 1,032 walks with 8,982 local moves, runs ten fragment-based shortest path tests across the six sign patterns, and recounts the background polynomials. It shares the input data.
- validation/masks.py recovers the focal interval of III directly from cell inclusion and the row indices of v3.20. Each bit of an integer denotes one of the 16,384 assignments. A move passes precisely those bits that select its rule. Unions at each cost give reachability for every assignment. The marked transitions operate on the left or right path fragment directly. To certify distance d the check requires reachability by d and rules out reachability by d−1.
- Of 42,778 unordered pairs of nine-step paths, 17 exceed 16 in the forced graph. Their distances may decrease in the selected graph. At height one the ordinary bound suffices unless the requested cap is one lower. In that case, 510 balanced cuts require testing for cap 25 and 118,240 for cap 26. The assignment-set check repeats all 118,750 tests and 35,936 lower witnesses. For the plan bounds it uses the row conditions and costs verified separately from the stored walks. Its log is results/masks.log.
- validation/document.py compares 11 bilingual tables, the seven references, and the registration text with stored checks. validation/records.py compares the packaged logs, PDF digest, lookup utility and manifest. The example lookup reads the census. Its output alone cannot certify the result.

During development an initial coverage test required the applicable plans to cover exactly the mixed-length pairs at distance 18. Some plans also cover shorter distances. The final checker reconstructs the required set by breadth-first search and tests inclusion. Extra coverage is harmless. The search results and thresholds were unchanged.

## Release checks

The file `results/input_check.json` identifies the starting files, the previous archive, and the unchanged program and data hashes. The 269 inherited files were checked against the previous release archive. The main proof code, its input data, the three shell commands, and the five registration paragraphs remain unchanged. The updates clarify forced distances, sufficient plan bounds and the height-one cut test. The additional assignment-set check uses the same finite model.

The source builds with Tectonic. The distributed PDF may contain additional provenance metadata. Its page text and 144 dpi renderings match the source build. The embedded links were checked as strings. No DOI resolution or public deposition is claimed.
