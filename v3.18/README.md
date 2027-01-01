# Generative Structural Theory v3.18

**822,085,189,632,000 Minimum-Cover Profiles Below Three Starting Covers**

Final version · 13 December 2026 · DOI 10.5281/zenodo.25107737  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

## What is counted

The three sources are the exact source profiles in final GST v3.17. Every record may have any realizable violation set contained in its corresponding source cap. The union includes 822,085,189,632,000 unordered profiles. Label counts include every injection realizing each profile; they do not restrict equal-violation records to the source's original labels. Reduction paths are not counted.

The region realizes all 1,225 shapes and 158 degrees but is not the unrestricted population. Its 1,843,200 reduced profiles are a proper subset of the 2,288,053,248 reduced profiles. The unrestricted six-bit count remains open.

## Reading guide

- `GST_v3.18_EN.pdf` and `paper.tex`: English paper, twelve pages.
- `PROOF_ja.md`: Japanese proof; no Japanese PDF is supplied.
- `REVIEW.md`: response to review record 32, completed and unperformed checks, and the original review questions.
- `ZENODO.md`: registration metadata and five references.
- `data/summary.json`: exact totals, source intersections, fixed IDs and rational probabilities. The complete 1494-digit six-bit labelled total is `total_labelled`.
- `data/records.json`: 563 cap entries, their exact multiplicities and 45-label realizations; 538 distinct violation sets.
- `data/factors.json`: the fourteen profile factors and normalized label factors (divide label counts by `2**62`).
- `data/shapes.json`: `[shape, profile_count, six_bit_labelled_count]`, all 1,225 shapes.
- `data/degrees.json`: `[degree, profile_count, six_bit_labelled_count]`, all 158 degrees.
- `data/unreduced.json`: `[number_of_nonreduced_records, profile_count, six_bit_labelled_count]`.
- `data/refinement.json`: the 86 additional source-III shapes and two explicit whole-cover replacements.
- `data/widths.json`: width factors, digit counts and approximations for widths six through nine.

All state, cell, reduced-record, cap and position IDs are zero-based and are different kinds of index. A side lists reduced-record IDs. A failure set lists cell IDs. A failure mask uses the increasing cell list of its cap. Source position order is the 19 variable positions of v3.17 followed by its 46 ordinary fixed positions.

## Reproduction

Use Linux or WSL, Bash, Python 3.10 or later with assertions enabled, g++ (or another C++17 compiler), and GMP with development headers. The preparation host used Python 3.12.16. The main programs impose an address-space limit of 27,500,000,000 bytes.

```bash
sha256sum -c SHA256SUMS.txt
bash run.sh
```

The default run compiles two complete marked counters and the inherited scalar counter in a temporary directory. It checks every coefficient, the explicit labels, the original scalar totals, all compact-formula coefficients, source-III refinement, width transfer and selector behavior. No SAT solver, SciPy or external download is needed. The manifest lists every other archive member and omits itself. The default programs compare data without rewriting it. Their `--write` option is for regeneration in a development copy.

`bash run.sh full` additionally runs the complete v3.17 verification, including its 128 individual cover checks and the older six checks. This optional inherited run also requires NumPy. The copied scientific inputs are unchanged, and their byte hashes are checked before the new calculations.

`results/final_replay.log` and `results/final_replay.json` record the default run repeated for this final version, including measured time and peak child-process resident memory. `results/replay.log` and `results/replay.json` preserve the draft run (70.628 seconds; peak child-process resident memory 178,098,176 bytes). `results/inherited_v317/` preserves the full v3.17 rerun completed before the v3.18 draft. That optional full run was not repeated during finalization. These three records and their measurements are distinct. Independent scientific verification remains open.

## Select or rank a profile

```bash
python3 -B code/select_cover.py --index 0 --width 6
python3 -B code/select_cover.py --index last --width 8
python3 -B code/select_cover.py --degree 819200 --index 1
python3 -B code/select_cover.py --shape 3 3 3 --index 0
python3 -B code/select_cover.py --shape --index last
python3 -B code/select_cover.py --rank examples/cover_1.json
```

Use at most one of `--degree` and `--shape`. An empty shape means degree one. Without either condition the index ranges from 0 to 822,085,189,631,999. A conditioned index is local to the requested class; the output also supplies its global index. `last` chooses the final index in that class.

The class order is I, II outside I, III. The first source position varies slowest. Pattern order is increasing failure mask. Ranking uses the unordered set of actual violations and ignores labels. Widths at least seven append the inherited exceptional record. These commands select representative labels for every profile; they are not a global rank of all labelled realizations.

The tests check the count and an indexed witness for every shape, both ends of every degree class, widths six through eight, invariance under record reordering, and ten invalid requests. `examples/unique_endpoint_unreduced.json` has degree one and twelve nonreduced records. The source-III new-shape examples have degrees 110,592 and 147,456.

## Local label indexing

The primary C++ counter also accepts `--select`. A job consists of `cap_id required_count marked_count`, then the required cell masks and marked cell masks, followed by the requested failure mask and a zero-based label index. Counts and indices use arbitrary-precision integers. `code/common.py` defines the input encoder. Twenty-eight first/last-pattern checks select the final label index; their assignments are in `examples/last_labels.json`. Every pattern also has its index-zero assignment in `data/records.json`.

## Source comparison and build

The 127 files under `parent/` are unchanged scientific files from final GST v3.17, including its 91-file v3.16 subset and the previous 55-file subset. Historical discovery files retain their original version's terminology and reference numbering. An optional comparison against the complete original ZIP is:

```bash
python3 -B code/check_parent.py /path/to/GST_v3.17.zip
```

Expected original SHA-256: `b3113320eb2afb37ff1efae617efebb3c4544bc50cf2e5e5bae157c5792b08e8`.

Build `paper.tex` with Tectonic or a suitable XeLaTeX installation. Fresh builds may differ in metadata, encoding and hashes. The separately distributed English PDF and the PDF in this ZIP are identical.

## Local handoff

Copy `GST_v3.18.zip` and `GST_v3.18_EN.pdf` to the established `L:...\V3\v3.18\` and `G:\マイドライブ\AI\V3\v3.18\` directories. Read both copies back and compare their byte sizes and SHA-256 values with the release receipt. Preserve `work\draft01\` and review record 32 separately. These local copies are not performed by the drafting environment. Zenodo upload is performed by Koji Okino.
