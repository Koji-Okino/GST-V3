# Generative Structural Theory v3.19

**Exact Reduction Histories: Twelve to Fifty-Eight Steps from One Minimum Cover**

Final version · 13 December 2026 · DOI 10.5281/zenodo.25124126  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## Scope and operation

This paper counts terminal histories of unordered violation profiles in the three ideals from final v3.18. One step changes exactly one record to a realizable proper subset of its violation set. A saturated step permits no realizable intermediate set. The count distinguishes intermediate profiles and the order of operations. Binary labellings of the same violation profile count as one realization for this purpose.

Every integer length in each interval occurs.

| Source | Strict steps | Saturated steps |
|---|---:|---:|
| I | 12–58 | 33–58 |
| II | 11–53 | 29–53 |
| III | 10–50 | 27–50 |

Across all 822,085,189,632,000 initial profiles in the union, the total number of strict terminal histories is

```text
3652159177512100239541890450929813035422246036521366915272934024224
```

Restricting to saturated histories gives

```text
148904418087899810699003143278279478432541146764905542534816387072
```

Both counts include one empty history for each of the 1,843,200 reduced profiles. The corresponding totals for unrestricted minimum covers remain unknown.

The height-58 profile is unique in this region. Among profiles with only one reduced endpoint, exactly twenty attain the largest height 39. Each has shortest length 12. A fourteen-set interval has one saturated three-step and nine saturated four-step chains between the same endpoints. This interval also proves non-gradedness in the unrestricted reduction order.

## Contents

- `GST_v3.19_EN.pdf`, `paper.tex`: English paper and source.
- `PROOF_ja.md`: Japanese proof.
- `ZENODO.md`: registration metadata and four references.
- `REVIEW.md`: response to review record 33, the eight review questions and limits of the checks.
- `data/local_orders.json`: all fourteen local orders, strict successors, cover edges, local path polynomials and constrained heights.
- `data/histories.json`: exact source, ideal, intersection, disjoint-class and union coefficients for both step modes; 407 distance-height pairs; separate degree-one counts.
- `data/non_graded.json`: all fourteen sets of the non-graded interval, explicit labels, cover relations and the two displayed chains.
- `data/parent.json`: hashes and sizes of 155 unchanged scientific/reproduction files from final v3.18.
- `examples/`: seven complete histories with 45-state labels for all initial records and replacements.
- `validation/check_tables.py` checks the two manuscripts' cap tables, the path counts, the joint distributions and the first-step decomposition in Section 7 against the inherited data.
- `validation/check_indices.py` exercises the distributed selector on the seven examples, all twenty one-endpoint maximizers, and the boundaries between initial classes.
- `results/` contains the replay logs, resource measurements and other checks described below.

All cell, state, dictionary, cap and position IDs are zero-based but have different meanings. New local masks use **all 140 cell IDs**, whereas the inherited v3.18 local pattern masks use the cells within a cap. Do not interchange them. The 630-entry computational dictionary includes 37 reduced sets unused in the region; 593 distinct sets occur in the region itself.

## Reproduction

Requirements: Linux or WSL, Bash, Python 3.10 or later with assertions enabled, a C++17 compiler and GMP development headers. New history code uses only the Python standard library. Main programs impose an address-space limit of 27,500,000,000 bytes.

```bash
sha256sum -c SHA256SUMS.txt
bash run.sh
python3 -B validation/check_tables.py
python3 -B validation/check_indices.py
```

The default run checks the 155 inherited files, repeats the v3.18 default run, then recomputes and compares the v3.19 data and examples without rewriting them. The new check enumerates local paths explicitly without memoizing continuation counts, compares fourteen rational EGF products, and checks an explicit 80-state product graph. It also performs 972 indexed round trips, 324 direct label-history checks, ten invalid-request checks and two direct whole-cover checks.

The separate table check rebuilds the cell IDs from the formulas in Section 1 and evaluates the 563 labels. It reads the v3.18 census and v3.17 templates directly. It propagates counts upward from minimal sets, clears factorial denominators and evaluates each product in a base larger than the sum of its coefficients. This allows integer multiplication with no carry between coefficients. The result is in `results/final_tables.log`.

The extra index test constructs a 12-step and a 39-step history from each of the twenty one-endpoint maximizers. It compares each pair of endpoints and verifies the ranks and labels. For each length and mode it also checks the first, last and a seeded sample index in every nonempty initial class after permuting the initial records. These cases are recorded separately from the 972 default round trips.

For the optional inherited checks, install NumPy and run the following command.

```bash
bash run.sh full
```

The full command begins with the same default computation, then calls the v3.17 full suite, including 128 individual cover checks and the older inherited checks. The two runs have separate logs. No external solver or download is needed for the default replay. Use `--write` only when deliberately regenerating data in a development copy.

## Reproduction records

| Files under `results/` | What they record |
|---|---|
| `final_replay.json`, `final_replay.log` | Default run for this version |
| `replay_full.json`, `replay_full.log` | Separate full run for this version |
| `final_pdf_check.json` | Saved English PDF, commands, references, links and rendering comparison |
| `final_tables.log`, `final_indices.log` | Additional manuscript and selector checks |
| `crosscheck.json`, `history_checks.json` | Deterministic outputs reproduced by both runs |
| `parent_archive_check.json` | Byte comparison with the original v3.18 ZIP, repeated at finalization |
| `replay.json`, `replay.log`, `pdf_check.json` | Historical measurements and PDF checks for research draft 01 |

Both final runs exited with status zero. The default run took 51.698 seconds with a peak child-process resident memory of 177,995,776 bytes. The full run took 669.993 seconds with a peak of 517,550,080 bytes. These timings come from separate runs and should not be added to estimate the time for a full replay.

The recorded command times are elapsed seconds. Memory figures describe peak resident memory for a child process. The address-space limit applies per process. The mathematical completeness argument uses the inherited finite census and reduced-cover classification. Independent scientific verification remains open.

## Select and rank histories

```bash
python3 -B code/select_history.py --source I --length 58 --index last
python3 -B code/select_history.py --source all --saturated --length 4 --index 0
python3 -B code/select_history.py --source all --length 0 --index last
python3 -B code/select_history.py --source all --saturated --rank examples/same_endpoint_3.json
```

The index is local to the specified source, step mode and length. `last` selects the last index. Source `all` orders initial profiles in the disjoint classes I, II outside I, III; descendants of the second class may enter the intersection. Source I/II/III starts from its single fixed violation profile. The output labels are representatives and need not be the source's original labelling.

Ranking identifies the initial coordinates from unordered violation sets and reconstructs them after each step. It ignores labels and supplied index/count/final-profile metadata; it validates the actual initial sets, steps, length, terminal condition and source/mode. The dedicated checker separately validates representative labels and the reported final profile.

## Inheritance and building

To compare the inherited files with the original archive, supply the path to the v3.18 ZIP.

```bash
python3 -B code/check_parent.py /path/to/GST_v3.18.zip
```

Expected original SHA-256: `5c962fd9e9f133139c9d03ea233ca751c44a28f146f513315deea31afa9963e8`.

Build `paper.tex` using Tectonic or a suitable XeLaTeX installation. A fresh build may differ in metadata and byte hashes. The standalone English PDF and the PDF included in this ZIP are byte-identical.

## Local handoff

Copy `GST_v3.19.zip` and `GST_v3.19_EN.pdf` to the established `L:…\V3\v3.19\` and `G:\マイドライブ\AI\V3\v3.19\` directories. Read both files back at each destination and check byte counts and SHA-256 against the final release receipt. Keep `work\draft01\`, review record 33 and its supporting files separate. The author handles Zenodo publication.
