# GST v3.17 final version

13 December 2026 · DOI 10.5281/zenodo.25107725

## Corrections from research draft 01

1. **Source III, Section 6.** The English paper and `PROOF_ja.md` now specify that the first T0 side is `[45]` and the Q11 side is `[74]`, in addition to the previously stated changes to Q4, Q16 and Q13. This makes the prose describe the actual third construction in `examples/templates.json`. The template data and its labels were not changed.
2. **The two Q4 queries, Section 5.** The English paper now lists the two 17-cell sets explicitly and states that each is adjoined to `I`. These are the same queries already present in `code/boxes.py` and the Japanese proof. A release-time sensitivity calculation, omitting only these two queries, gave 2,665 candidate shapes and a maximum of 3,686,400, agreeing with the supplied review summary. The weakened candidates are not asserted to be realizable covers.
3. Draft status was replaced by final-version status in the paper and reading guide. The English PDF was rebuilt; the retained review checklist now points to this note. Historical discovery and reproduction logs remain unchanged. No mathematical conclusion was altered.

The 127 original scientific and computational files (the contents of `code/`, `data/`, `discovery/`, `examples/`, `parent/`, and `proofs/`, plus `run.sh`) are byte-identical to draft 01. These include the 91 inherited files and their 55-file predecessor subset.

## Source and scope of the supplied review

The release follows the review summary identified as literature check 31, supplied in the conversation. It reported no mathematical discrepancy and the two wording findings above. It also reported correction of a comparison omitted from its own acceptance condition, with its control checks changing from 18/19 to 19/19.

The original `literature_check_31.md` and the `checks31` files were not attached to this release session. They are not included here, and their contents, hashes and reported L:/G:/Drive placements were not independently inspected for this release. The supplied account of those checks is distinct from the commands actually rerun below. The retained `REVIEW.md` is a checklist, not that review report.

## Checks performed for this release

The supplied draft ZIP and separate PDF matched the following sizes and SHA-256 values:

| Input | Bytes | SHA-256 |
|---|---:|---|
| `GST_v3.17_research_draft_01.zip` | 38,099,279 | `bfb20909765830e8ae21f81bfe8c53255b19896cffc4c7ddcd5e8d847c4cd93b` |
| `GST_v3.17_research_draft_01_EN.pdf` | 118,375 | `465d2ece7a0e95dfd8f504f909732c7acf3a4787f83db90f83963429653889e0` |

The 141 ZIP members passed CRC checks, all 140 draft manifest entries matched, and the separate and embedded draft PDFs were byte-identical. The corrected source-III specification was checked against all 19 variable positions in the third template. Both displayed Q4 sets were checked against the executable input and the Japanese proof; each full query has 38 cells and is private to Q4.

Final reruns use the unchanged verification programs with Python assertions enabled and an inherited address-space limit of 27,500,000,000 bytes. Exact commands, return codes, elapsed times and cumulative peak child RSS observations are recorded in `results/final_run.json`. The corresponding logs are:

- `results/final_full.log`: `bash run.sh full`, including all 128 individual family checks and the full v3.16 computation with six inherited checks.
- `results/final_search.log`: `python3 -B code/check_search.py`, checking the second set of 33 label assignments.
- `results/final_comparison.log`: `python3 -B discovery/compare.py`, checking the Q19 refinement from 1,317 to 1,225 shapes and the 92 discarded candidates.

### Final rerun outcome

All three commands exited with status zero. The full output is byte-identical to the archived default output with the additional 128-family check line, followed by the archived full parent output. The additional label check and Q19 comparison also reproduce their archived logs byte for byte.

| Stage | Seconds | Cumulative peak child RSS (bytes) | Exit |
|---|---:|---:|---:|
| full | 797.099 | 517,574,656 | 0 |
| search | 0.203 | 517,574,656 | 0 |
| comparison | 1.180 | 517,574,656 | 0 |

The peak RSS is the largest child observation seen so far, not aggregate memory for the host.

The final English PDF was built from `paper.tex` with Tectonic and has 12 pages. All pages were rendered and visually inspected, with the revised Sections 5 and 6 also inspected at page size. Extracted text was checked for the final status, date, DOI and both corrections. The delivered PDF was compared with the local build: all 12 pages have exactly equal extracted text, rendered pixels at 108 dpi, and link targets and rectangles. Its file encoding and hash differ from the local build; the delivered copy is used inside the ZIP. The external reference DOI is a clickable full URL. Its authors, title, year, series, volume and pages were checked against the publisher's chapter page at https://doi.org/10.1007/978-3-319-94144-8_26. References 1–5 retain the supplied bibliographic metadata.

These reruns are preparation-side reproducibility checks using the archived inputs and implementations. SAT solving and discovery searches were not rerun; the stored RUP certificate and explicit labels were checked directly. The separate original v3.16 ZIP was not supplied for a fresh archive-to-archive comparison; the embedded 91-file hash check was rerun. Independent scientific verification remains open, as does the unrestricted count of labelled minimum starting covers.

## Distribution and local archiving

The distribution consists of `GST_v3.17.zip` and `GST_v3.17_EN.pdf`. The ZIP contains the same English PDF and the Japanese proof as `PROOF_ja.md`; it contains no Japanese PDF. The manifest lists every other ZIP member and omits itself. Final delivery hashes are supplied with the downloadable files.

After downloading the two final files, copy both to the established local `L:\...\V3\v3.17\` directory and to `G:\マイドライブ\AI\V3\v3.17\`. Read back both copies and compare byte sizes and SHA-256 values with the delivery values. Keep the draft and the review working files under `work\`. The files are below 400 MB. These local copies have not been made by this release session.

Zenodo upload is performed by Koji Okino. Use `ZENODO.md` for the title, description, keywords, creator and six references.
