# GST v3.21 · Four Binary Choices Determine the Rewrite Diameter

Preprint · Koji Okino · SD Lab LLC · 13 December 2026  
DOI 10.5281/zenodo.25124158 · ORCID 0009-0003-9273-9813

A move applies a selected reversible rule to consecutive steps on one record or exchanges adjacent steps on distinct records. We fix a minimum reusable system of v3.20 for the entire transformation. For each pair of endpoints we take the largest shortest distance between two saturated histories. We then maximize over the three ideals together.

The answer is 1,585 if the choices in rows 403, 424, 454 and 477 agree, and 1,584 otherwise. Changing row 477 alone moves the standard system from the first case to the second. The same four endpoint pairs attain the maximum for every system. The short proof uses 16 local graphs. A separate calculation builds all 104,976 assignments on the decisive interval.

## Reading order

- The English PDF and its source `paper.tex` contain the theorems, two diagrams and the proof. The corresponding Japanese proof is in `PROOF_ja.md`.
- `REVIEW.md` lists eight checks and explains finding O1. `ZENODO.md` contains the registration text. `discovery/README.md` explains how to inspect the finite calculations.
- `SHA256SUMS.txt` lists all files except itself. Run `sha256sum -c SHA256SUMS.txt` in the extracted root.

## Try the examples

Run these commands individually from the extracted root. They write JSON to standard output. The first three are printed in Section 10.

```bash
python3 -B code/transform.py examples/standard_start.json examples/standard_target.json
python3 -B code/transform.py examples/standard_start.json examples/standard_target.json --bits 0001
python3 -B code/transform.py examples/graded_start.json --graded
python3 -B code/transform.py examples/ones_start.json examples/ones_target.json --bits 1111
python3 -B code/transform.py examples/graded_start.json examples/graded_target.json
python3 -B code/transform.py examples/second_start.json examples/second_target.json --bits 0001
```

| Command | Exchanges | Local moves | Certified quantity | Matching file under examples |
|---|---:|---:|---|---|
| 1 | 1,514 | 71 | distance 1,585 | standard_moves.json |
| 2 | 1,514 | 70 | distance 1,584 | one_change_moves.json |
| 3 | 1,514 | 68 | diameter 1,582 | endpoints of graded_start.json |
| 4 | 1,514 | 71 | distance 1,585 | ones_moves.json |
| 5 | 1,514 | 68 | distance 1,582 | graded_moves.json |
| 6 | 1,248 | 69 | distance 1,317 | second_moves.json |

Commands 1 and 2 use exactly the same two histories. Command 4 uses a different first path for the all-one word. Command 3 takes just the endpoints and ignores the history. All indices are zero-based.

## Selecting rules and supplying histories

A history file contains `start` and `end`, each an unordered list of 65 vertex IDs from `parent/data/vertices.json`, and `steps`, an ordered list of pairs [old ID, new ID] of downward cover neighbours. Extra fields in the saved inputs give v3.20 indices and are ignored by the transformer. For `--graded`, supply a single object with the two endpoint lists. A pair with more than one possible saturated length is rejected in this mode.

`--bits` takes four binary digits in row order (403,424,454,477) and sets all other choices to zero. Alternatively `--system` selects any integer from 0 through 4,458,050,224,127 without commas. Use zero for the standard catalogue and 1179648 for the single change above. Systems 130735669248 and 2229408497664 have alternating words 010101 and 101010 in order (367,385,477,454,424,403) and leave all other choices at zero.

`parent/data/bridges.json` gives the 771 rows with standard sides. The 23 variable rows in `data/catalogue.json` are in increasing row order. Each digit selects a pair in its options list. The components are ordered by least vertex ID. Their path lists are lexicographic, and the second list varies fastest in the Cartesian product. Interpret the digits in mixed radix with the last row varying fastest. The functions `encode` and `decode` in `code/metric.py` implement this convention.

Each emitted move uses the current step list after all preceding moves.

- [i, -1] exchanges steps i and i+1 on different records.
- [i, row, side] replaces the sequence of edges of side 0 or 1 starting at i by the edges of the opposite side. Use the selected option for a variable row and the standard sides for a forced row.

The program checks the replay. The fields `lower` and `upper` bound the shortest distance. A true `optimal` certifies equality. A false value leaves optimality undecided. The routine constructs a route even when the two bounds differ. The graded diameter calculation is exact for any eligible pair.

## Reproduction

Use Linux or WSL, Bash, Python 3.10 or later with assertions enabled, and a C++17 compiler compatible with g++ and its population-count builtin. The default and full modes also require the GMP C++ development libraries. The inherited full calculation requires NumPy. A writable temporary directory must permit executable binaries. Use Python with `-B` to avoid creating extra files in the inherited tree.

```bash
bash run.sh local
bash run.sh
bash run.sh full
python3 -B validation/check_manuscripts.py
```

Choose one of the first three commands. Each checks the 206 inherited files against `data/parent.json`, then runs the new computations. The default also runs the v3.20 default calculation. Full mode invokes the v3.20 full calculation in its place. The last command is a separate document check. No external downloads are needed to reproduce the mathematics. To compare with a separately obtained final archive, use `python3 -B code/check_parent.py /path/to/GST_v3.20.zip`.

The standard run regenerates the numerical tables and examples in memory and compares their bytes against the supplied files. It compiles the additional scan in a temporary directory. No program needs to write to the extracted tree. The optional internal developer flag `--write` on generation scripts replaces outputs and should be omitted for verification.

The English PDF can be rebuilt from `paper.tex` with Tectonic and the usual LaTeX packages including mathpazo, Helvetica, Courier, microtype, booktabs, fancyhdr, TikZ and hyperref. Source builds can differ in timestamps, font versions and document metadata. The distributed PDF is the reference copy for byte comparisons.

## Release checks and readback

Run the following from the extracted root. The first two tests are additional checks for Sections 3 and 7. The third reads the manifest, the archived measurements and logs, and the distributed PDF. Its optional `--replay` mode also reruns the local calculation, both additional tests and the document check. It compares all four outputs byte for byte with the archived logs. It does not launch the inherited full calculation.

```bash
python3 -B validation/check_graded.py
python3 -B validation/check_cuts.py
python3 -B validation/check_records.py
python3 -B validation/check_records.py --replay
```

The graded test covers 2,880 distinct endpoint pairs across the three disjoint upper classes, all 15 graded local intervals with variable rules and all 64 six-bit words. It constructs histories that realize the diameter in every case. The marker test allows all choices together and checks 148,960 distances in a graph of 2,660 states. See `discovery/README.md` for the sampling rule and the relaxation.

### Measured runs for this release

| Calculation | Command | Seconds | Peak child RSS in bytes | File stem under `results/` |
|---|---|---:|---:|---|
| Default | `bash run.sh` | 105.185 | 178,057,216 | `final_replay` |
| Full, including inherited checks | `bash run.sh full` | 659.700 | 517,513,216 | `final_replay_full` |
| Local, fresh extraction of input | `bash run.sh local` | 38.391 | 84,934,656 | `input_local` |
| Graded pairs | `python3 -B validation/check_graded.py` | 16.495 | 40,034,304 | `final_graded` |
| Marker distances | `python3 -B validation/check_cuts.py` | 1.180 | 23,494,656 | `final_cuts` |

Each stem identifies a JSON measurement and a corresponding log. All runs above exited successfully. The address-space limit was 27,500,000,000 bytes per process. Peak child RSS is the largest child maximum resident size reported by Linux, in bytes. It is measured separately for each run. Elapsed times are specific to this preparation environment and some jobs ran concurrently.

The full command includes the inherited proof checks and 65,053,380 graph recoveries. Its output matches the inherited full log between the first input check and the v3.21 calculations. The default output matches the previous default output. The 206 inherited files were also compared byte for byte with the separately obtained v3.20 final ZIP. See `results/parent_archive_check.json`, `results/final_manuscripts.log` and `results/final_pdf_check.json`.

### Input history and finding O1

The supplied research draft 01 included measurements for its default run (103.813 seconds, 178,118,656 bytes) and a separate v3.20 full run (693.901 seconds, 517,480,448 bytes). We retain those input records as `results/replay.*` and `results/parent_full.*`. The original `results/manuscripts.log` and `results/pdf_check.json` refer to the input documents. Use the files beginning with `final_` for this release.

The accompanying report also mentioned a local readback run of 24.068 seconds and 84,873,216 bytes, and 2,880 additional graded cases. The original logs and sample selection were unavailable. These historical values are recorded in `results/input_check.json` solely for provenance. The new local run used a fresh extraction of the input archive. The new graded test specifies its own deterministic sample. None of the historical readback figures is used in a proof.

All 237 original calculation files are unchanged. These include `run.sh` and the original contents of `code/`, `validation/`, `data/`, `examples/` and `parent/`. The three new validation scripts are separate from `run.sh`. The scripts share inherited inputs and premises. All reported checks form part of preparation. Independent scientific verification is open.

The diameter for arbitrary replacements of at most four steps per side, the exact maximum for ideal III alone and the unrestricted diameter remain open.
