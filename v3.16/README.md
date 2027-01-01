# GST v3.16 | Preprint

**Exact Label Counts for Reduced Minimum Witness Covers and a Length Transfer Law**

Koji Okino · SD Lab LLC · 2026-12-13  
DOI 10.5281/zenodo.25107710

The 2,288,053,248 profiles classified in GST v3.15 are assigned exact multiplicities. The six-bit total of labelled reduced minimum covers has 1,487 digits. A common multiplier determines the total at every fixed larger width. There is also a separate complete count of possible new records when the unique largest feasible subset of the original records is retained exactly. The six-bit base total for all minimum covers with reduction optional remains open.

## Reading order

1. `GST_v3.16_EN.pdf` is the ten-page paper. Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`.
2. `data/counts.json` gives 138 six-bit ordinary counts, exceptional prefix counts by number of pairs and triples, and all 27 positive and exact repair counts. Each row of `repair_table` gives a status triple, the count imposing only its nonzero successful cells, and the count for that exact triple. Split statistics alternate cache sizes and completed split counts at levels 1 to 5, with IDs 1000 to 1026 for requirements in lexicographic status order.
3. `data/weighted.json` contains all 36 coefficients by six-bit violation total, the extreme multiplicities, and exact totals at widths 6 to 9. The indices in its `extremes` field are representatives. The first minimum is 644,572,686 and the last maximum is 2,238,047,710. The separate file `data/extrema.json` gives the first and last index on each side, the counts of tied profiles (4,096 and 24,576), and their distributions by six-bit violation total. These are decimal integers. Use arbitrary-precision arithmetic when reading the JSON. A floating-point parser will lose accuracy.
4. `examples/width6.json`, `examples/width7.json` and `examples/width8.json` give the labelled covers at index floor(total/2). `examples/patterns.json` gives a six-bit repair for each of the 24 possible exact statuses. Entry zero is the example with eight reductions.
5. `ZENODO.md` contains the bibliographic record. `REVIEW.md` gives a verification checklist and scope notes. `SHA256SUMS.txt` covers every other archive entry.

All indices start at zero. States use lexicographic order on (a,b) with 0 <= a <= b <= 8. Labels are integers read from the least significant bit. Dictionary IDs refer to `previous/data/records.json`. Original record IDs refer to `previous/previous/upstream/records72.json`. These are distinct numbering systems.

## Reproduction

Extract into a fresh directory. Use Linux or WSL with Bash, Python 3.10 or later, g++ with C++17 and the GMP development headers and libraries. NumPy is required for the inherited graph checks. Leave Python and C++ assertions enabled. The new counting programs set a process address-space limit of 27,500,000,000 bytes. The recorded run used Python 3.12.16, NumPy 2.3.5, g++ 14.2.0 and GMP 6.3.0.

```sh
sha256sum -c SHA256SUMS.txt
bash run.sh
bash run.sh full
python3 -B code/check_intervals.py
python3 -B code/check_discovery.py
python3 -B code/check_extrema.py
python3 -B code/check_ties_dp.py
```

The full command includes the basic command's checks. Run the full command once, followed by the four additional Python checks above. The optional inverse checks of the record indices are described below. Both shell commands compile two programs in a temporary directory and compare freshly computed results to the stored files. The full command adds the Python component calculation for all 138 ordinary counts and the six inherited checks. It replays the supplied proof certificates. No SAT solver is needed for the counts or checks.

`results/full.log` and `results/environment.json` record the full run. The latter gives elapsed seconds and Linux peak resident set size for the largest child in bytes, without summing simultaneous processes. `results/run.log` is the basic portion of the full run. Other logs give the individual checks. `results/intervals.log` covers the separate interval test. The two checks of ties run separately from the full command. Their outputs are in `results/extrema.log` and `results/ties_dp.log`. The graph counts in the inherited replay refer to the representatives of GST v3.15. They do not enumerate the new labelled families.

## Construct an indexed cover or repair

```sh
g++ -O3 -std=c++17 code/splits.cpp -lgmpxx -lgmp -o /tmp/gst316-splits
python3 -B code/select_cover.py /tmp/gst316-splits 6 0
python3 -B code/select_cover.py /tmp/gst316-splits 7 last
python3 -B code/select_cover.py /tmp/gst316-splits 8 123 --repair
```

Use a width of at least 6 and a nonnegative decimal index smaller than the class size. The word `last` selects the final index. The mathematics covers all finite fixed widths in this range. Computing and printing very large integers requires resources growing with the width.

By default the result includes all label lists, their dictionary IDs, the corresponding v3.15 profile index, and the total violations. At six bits the virtual exceptional ID 20 is used only for the v3.15 profile index. Each wider index is divided by the transfer multiplier to find the underlying six-bit cover. See Section 8 of the paper for the order within each profile. The program implements selection by index. The inherited inverse function ranks violation profiles only.

With `--repair` the result contains the original retained IDs, the added labels, their violations, and all possible reduced dictionary IDs for the added record. Keep the original labels unchanged, padding with high zeros as necessary. Divide the repair index by the six-bit repair count. The remainder picks the low six bits, and the quotient supplies the high suffixes in state order.

## Checking the order within one record

After compiling the split program as above, run

```sh
python3 -B code/check_order.py /tmp/gst316-splits
```

This script recovers the first, a seeded interior and the last index from the corresponding labels for every one of the 138 ordinary sets. It also checks those three positions for the exceptional record at each of widths 7, 8 and 9. It computes earlier branch lengths from a component enumeration, then combines the ranks of the two children. For an exceptional leaf it ranks the distinct high suffixes in increasing state order. The results are in `results/order.log`. These 423 cases check the implementation on samples. The proof of the bijection uses the full recursive partitions.

## Calculation map

| File in `code/` | Role |
|---|---|
| `base.py` | Read the v3.15 model and specify cells and requirements |
| `splits.cpp` | Enumerate capacity-constrained binary splits and select assignments |
| `low.py` | Enumerate bipartite component orientations and select exceptional records |
| `count.py` | Count ordinary and exceptional maps and invert the 27 positive repair counts |
| `direct.cpp` and `check_direct.py` | Check exceptional blocks and compute exact repair statuses by marking failed cells |
| `aggregate.py` | Weighted 49-test recurrence and multiplicity extremes |
| `independent_sum.py` | Weighted inclusion–exclusion with the 23 decisive tests |
| `check_extrema.py` | Enumerate the nine constrained and six free groups separately, then rank all profiles tied at either extreme |
| `check_ties_dp.py` | Recompute tied counts, violation totals and endpoints with all 49 tests |
| `check_order.py` | Recover sampled ordinary and exceptional record indices from the selected labels |
| `identities.py` | Check the transfer polynomial, free groups, modes and exact arithmetic |
| `select_cover.py` | Select a labelled cover or repair from its index |
| `check_examples.py` | Check labels, profile membership, repair witnesses by hitting sets, and invalid indices |
| `check_intervals.py` | Check ends and neighbours of 1,000 sampled weighted intervals |
| `check_discovery.py` | Compare the early runs in `discovery/` with the final tasks and counts |
| `check_parent.py` | Check inherited bytes and optionally run the inherited verification scripts |
| `find_patterns.py` | Optional search for concrete examples using PySAT |

`data/inherited.json` lists SHA-256 digests of 55 files under `previous/`. Their paths after removing this prefix are their original paths within the final GST v3.15 archive. They include the 52 monitored inputs, the input manifest and two proof generation records. The original archive is optional for comparison.

```sh
python3 -B code/check_parent.py --zip /path/to/GST_v3.15.zip
```

The source ZIP has SHA-256 `455ce9e0379af88cd0e2bb383e6c5f67443ca4737174c3c722225c16a0abeefe`. The original source comparison and replay are retained in `results/parent.log`. The current replay in `results/full.log` checks the 55 inherited files against their digests without requiring the original ZIP.

## Additional notes

The optional search `python3 -B code/find_patterns.py` used python-sat 1.9.dev27 and CaDiCaL 1.9.5. A different solver build can choose other valid examples. The stored examples are checked from their labels without a solver. Use `--write` only to regenerate data in a disposable copy. It is unnecessary for verification and can change checked files.

The PDF was typeset with Tectonic 0.17.0 from `paper.tex`. Run `tectonic --keep-logs paper.tex` in a separate build directory containing that file. The metadata and render comparison with the delivered document are in `results/pdf_delivery_check.json`. Compiling the source again can change timestamps, fonts or provenance metadata. The standalone PDF and the archived PDF were compared byte for byte.

These are author-side calculations using shared finite inputs. Independent scientific verification remains open.
