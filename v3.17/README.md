# Generative Structural Theory v3.17

**One Minimum Witness Cover Can Reach 819,200 Reduced Profiles**

Final version · 13 December 2026 · DOI 10.5281/zenodo.25107725  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## Reading guide

The English paper is `GST_v3.17_EN.pdf`. Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`; no Japanese PDF is supplied. See `REVIEW.md` for the retained seven-point review checklist, `RELEASE_NOTES.md` for the final corrections and verification scope, and `ZENODO.md` for the registration metadata. References are numbered as in the paper.

The finite problem is for a single canonical word. The width-six convention uses 65 records and a query bound of 37. At any fixed larger width it uses 66 records and a bound of 38. An outcome is an unordered reduced profile. Different paths or labels with that profile contribute a single outcome. A shape lists the nontrivial numbers of choices at individual records. Its product is the degree of a starting cover. The distribution of starting covers over shapes has not been computed.

## Verification

Extract into a fresh directory and run commands from its root. Use Linux or WSL with Bash and Python 3.10 or later, assertions enabled. The default checks use the standard library. The extended run also uses NumPy, g++ with C++17, and GMP with its development headers. The working environment used Python 3.12.16. The computation sets a 27,500,000,000-byte address-space limit in the main Python programs. No SAT solver is needed for verification.

```bash
sha256sum -c SHA256SUMS.txt
bash run.sh
python3 -B code/check_search.py
python3 -B discovery/compare.py
```

For the longer run, replace `bash run.sh` with `bash run.sh full`. This adds direct hitting-set computations for all 128 families and runs `bash parent/run.sh full`. The two additional Python commands check a second set of explicit assignments and the last refinement of the upper bound. No external download is made by the verification scripts. The manifest covers every other file. It omits itself.

### Recorded runs

The following stages were run separately. Durations are observations on the preparation host. Peak figures are the largest reported child resident set, in bytes, for that stage. They are not total system memory measurements.

| Stage | Time in seconds | Peak child RSS | Evidence |
|---|---:|---:|---|
| Default verification | 73.271 | 206,274,560 | `results/replay.log` and `replay.json` |
| All 128 direct checks | — | — | `results/all_families.log` |
| Full parent run including six inherited checks | 684.789 | 517,447,680 | `results/parent.log` and `parent_run.json` |

The full parent output matched the recorded v3.16 full log byte for byte. The direct checks and the default eight envelopes use the same hitting-set routine. The separate scripts implement arithmetic and enumeration checks on shared inputs. All tests in the table were part of draft preparation. Final-version reruns are recorded separately in `results/final_run.json` and the corresponding `results/final_*.log` files. Independent scientific verification remains open.

## What to inspect

| Path | Role |
|---|---|
| `parent/previous/data/records.json` | 222 dictionary entries. Cell and dictionary IDs start at zero. |
| `parent/previous/data/profiles.json` | 139 active entries, group supports and the options used in [4]. |
| `data/exclusions.json` | 37 pairs of required failures and required successes, in that order. Preserve key order when regenerating the proof. |
| `code/exclusion.py` and `proofs/exclusions.json` | Rebuild the joint CNF and verify a hinted reverse-unit-propagation trace. Six malformed controls must fail. |
| `code/boxes.py` and `data/upper.json` | Local filters, private tests, the block calculation, maximal choices, all 1,225 sorted shapes and the spectrum of 158 degrees. |
| `code/crosscheck.py` | Alternative generation by unions, followed by enumeration of 677,760 block tuples. This reads the original option and cell data directly. |
| `examples/records.json` and `examples/templates.json` | 33 additional six-bit injections and three starting constructions. |
| `code/construct.py` and `data/lower.json` | Recompute violations, check containment, prove coverage by hitting sets, compare upper and lower shape sets. |
| `code/shapes.py` and `data/products.json` | Direct expansion of the three products, their overlaps, and the three maximal shapes. |
| `data/families.json` | All 128 maximum endpoint families in selector order. Each contains 19 variable sides. Fixed entries are implicit. |
| `code/overlap.py` and `data/overlap.json` | Blockwise union and exact labelled weights, including the three membership classes. |
| `code/intersections.py` and `data/intersections.json` | All 8,128 pair intersections, the 32 triangles and an inclusion–exclusion check of the weights. |
| `discovery/` | Optional generation scripts and the last comparison, with an explanation of their evidential status. |

## Construct a starting cover and select an endpoint

```bash
python3 -B code/select_cover.py --width 6 --degree 819200 --index 409600
python3 -B code/select_cover.py --width 7 --shape 5 5 5 --index 62
python3 -B code/select_cover.py --width 8 --degree 1 --index 0
python3 -B code/select_cover.py --width 6 --family 127 --index last
```

Use exactly one of `--degree`, `--shape` or `--family`. Shapes omit factors of one. An empty `--shape` requests degree one. The degree selector takes the first matching sorted shape in lexicographic order. A shape selects one representative construction. Family IDs run from 0 through 127. Indices within a family start at zero and end at degree minus one. The first side varies fastest, with IDs in increasing order within each side. `last` selects the final index.

The result gives both sets of labels and the profile index in [4]. The field `alternatives` holds dictionary IDs, not cell numbers. At six bits ID 20 is included only for the [4] ranking convention. At higher widths the selector pads ordinary labels with high zeros and uses the inherited seven-bit exceptional record. The fixed records follow the 19 variable positions in the output.

Files `examples/width6.json`, `width7.json` and `width8.json` correspond to Section 10. The tests reconstruct an index from the selected IDs, check labels on every shape and on both ends of all 128 families, and verify refusal of ten invalid inputs. The default run checks computed data without rewriting it. The internal `--write` switches are for regenerating comparison files in a development copy only.

## Parent comparison and paper build

The 91 files in `parent/` are unchanged selections from GST v3.16 [5], including the prior 55 files. Their SHA-256 values are in `data/parent.json`. With the original archive available, the following optional command also compares the archive digest and every inherited byte string.

```bash
python3 -B code/check_parent.py /path/to/GST_v3.16.zip
```

The original archive has SHA-256 `51ee5bc2fc1fc042e71358f71d7948b89c85eb34c1921bf83e2b678cc95394eb`. The recorded result is `results/parent_compare.log`. This archive does not require a separate parent download for ordinary verification.

Build the English paper with Tectonic or XeLaTeX. The supplied PDF and its separately distributed copy are identical. Fresh PDF builds may have different metadata and file hashes.
