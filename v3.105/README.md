# Generative Structural Theory v3.105

**Two-Root Recovery and Projection Centers for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25450189

## Scope

Sections 1–5 concern the case of transcendence degree one in the normalized degree-nine problem. A full split has two distinct moving roots. The recovery in Theorem 1 fixes the labels, multiplicities, stationary data and three full splits. It uses only the identities of those three splits, without their unknown coefficients. Among the moving roots on the other labels select m − 8 roots, including the moving double root if present. Theorem 1 recovers all normalized coefficients. This means two selected roots when m = 10.

In the equality case, Theorem 2 excludes simultaneous fullness of H and N, and of J and O. It bounds the numbers of movement vectors by 101 and 40. Neither these vectors nor the inherited word counts certify existence. The lower bound on moving roots remains ten. Theorem 3 is conditional on a double root and primitive exterior degree six. It identifies two distinct real ramification points, an excluded interval for the product of the normalized slopes, and an invariant of the coefficient conic.

Section 6 applies without the transcendence hypothesis. Six new components at infinity cost 36 + 36 + 36 in the degree bound, leaving B = 30,888. The two tangent fiber bounds are each 108,108. The bound at level one is 92,664. The theoretical test for a real analytic arc at original Jacobian rank 15 goes through order 92,664. No expansion to that order is claimed. The total 138,996 assumes finiteness. Existence, finiteness, exclusion of all double roots in transcendence degree one and the degree-nine bound 18 remain open.

## Changes from v3.104

| Quantity | v3.104 | v3.105 |
|---|---:|---:|
| Distinct moving roots at transcendence degree one | at least 10 | at least 10 |
| Degree bound for the curve cycle | 30,996 | 30,888 |
| Fiber of either tangent ratio | 108,486 | 108,108 |
| Fiber at level one | 92,988 | 92,664 |
| Fiber of the projection at infinity | 30,996 | 30,888 |
| Taylor order at original rank 15 | 92,988 | 92,664 |
| Total number of realizations if finite | 139,482 | 138,996 |
| Realizations with a double split other than F | 309,960 | 308,880 |
| Integer bases with an infinite fiber | 30,996 | 30,888 |

## Files and provenance

- The English preprint `GST_v3.105_EN.pdf` has 30 pages. Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`. The two sources use the same 66 numbered displays.
- `ZENODO.md` gives the registration text. `REVIEW.md` records the revisions after check record 120 and the 20 proof checks. These checks document the preparation of the preprint. They do not establish independent peer review.
- `data/source_sha256.txt` records the preceding v3.104 distribution ZIP and seven byte-identical members. The input archive SHA-256 is `81ab9dd8a68cc65ffa67f0c65ad7b605e97709ece05f7ffcee88778afa28bb1e`.
- `data/survivors.txt` and `data/orbits.tsv` give the 48 signed orders and fourteen classes. `results/f_assignments.tsv` has 212 sign records in 36 placements on 30 words in eight classes, conditional on the double-root hypothesis. The programs regenerate this table and check it by a second method.
- `results/motion.tsv` lists 358 inputs, and `results/final.tsv` classifies the 151 rows reaching the last interpolation step. Read vector strings as text to preserve leading zeros.
- `results/` also contains computation logs, both build logs and a per-page comparison record. `SHA256SUMS.txt` covers every member except itself.

## Reading the two movement tables

Use the order ABFHIJLNO. The entries count distinct moving roots. The marks G, K and M are fixed. Epsilon one means a moving double root of F. Epsilon zero includes a stationary double root. The first-stage input counts use the 48-word marking restriction. They are upper bounds before applying the extra tests.

| Reason in motion.tsv | Meaning | Epsilon 0 | Epsilon 1 |
|---|---|---:|---:|
| sign | Incompatible with the second line of (5) | 0 | 16 |
| moving | Third direction on the center moves | 67 | 34 |
| pencil | No common extension degree in (9), (16), (17) | 54 | 0 |
| simple | Degree exceeds the product bound | 4 | 0 |
| V4 | Four-cycle and biquadratic contradiction | 2 | 0 |
| q | Degree fails (20) | 0 | 26 |
| special | Partial split excluded by (22)–(28) | 0 | 4 |
| free | No third direction after the previous tests | 109 | 42 |
| **Input** | | **236** | **122** |

In a pencil witness, each label is followed by its degree. In a q witness the fields give the center, tested label, labels on its plane, and strict violation of (20). For a free row the witness lists the full labels. In the final table, `fixed-A` and `fixed-B` refer to (29) in the original and reflected charts, respectively. The labels `double-A` and `double-B` refer to the two evaluations of (24) on stationary I in the corresponding chart. The two fixed tests remove eight rows. The two double tests remove two more. This leaves 141 pairs consisting of the flag and the vector.

| Moving double root | 3 full labels | 4 full labels | 5 full labels | Retained |
|---|---:|---:|---:|---:|
| Absent | 20 | 77 | 4 | 101 |
| Present | 28 | 12 | 0 | 40 |
| Total | 48 | 89 | 4 | 141 |

The four vectors with five full labels are `002020222`, `002022220`, `002220202` and `002222200`. All four have a full F. The signed orders, movement vectors and points of the realization set are different objects.

## Reproduction

Tested with CPython 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 and MuPDF 1.26.11. Use Python 3.11 or newer and run from a clean extracted directory. Use -B to keep the tree unchanged. Do not use optimized mode because assertions perform checks. The programs set an address-space ceiling of 27,500,000,000 bytes where RLIMIT_AS is available. Elsewhere the host must provide any required resource ceiling. The computations run sequentially.

```sh
python -B code/manifest.py ../GST_v3.105_distribution.zip
python -B code/replay.py
python -B code/pdf_check.py
```

The ZIP argument is optional for the manifest check. To compare the seven inherited files directly, supply the v3.104 release ZIP to replay.py as its only argument. The replay uses a temporary directory. It compares thirteen computation logs and three regenerated TSV files. The calculations behind the earlier theorems cited as inputs are outside this replay.

- f_support and sign_recheck use the split indicators and signed orders of v3.104. Formula numbers printed by sign_recheck refer to that version.
- motion and recheck enumerate by different methods. The second uses integer minors and ignores the witness column. final_filter and partial_check check the interpolation decisions. partial_check also proves the displayed discriminant identities by exact algebra.
- conic_check verifies the algebraic identities supporting Section 5 and uses exact coefficient tests for the intervals in (38)–(49). The integrations, sign arguments and zero counts are explained in the proof.
- lifted supplies the thirteen-coordinate ring and equations. Its header identifies the version in which the model originated. quadric, plane_extra and conjugate verify the three stages of Section 6. Their successive partial degree bounds are 30,960, 30,924 and 30,888. bounds checks the final arithmetic. documents checks metadata, titles, references, displays, PDF structure and the inherited partition.

### Rebuilding the English PDF

Use a new directory outside the archive for each run. The build uses pdfLaTeX, the fonts and packages in the source, two passes per build and a fixed epoch. The retained logs identify the TeX Live 2025/dev Debian environment and pdfTeX 1.40.26. Versions, fonts and rendering libraries can affect exact reproducibility.

```sh
python -B code/rebuild.py ../rebuild105
python -B code/pdf_check.py ../rebuild105
```

The two clean typeset outputs agree byte for byte. The distributed PDF was read back after storage. Its bytes differ from the build, with identical page text and 100 dpi RGB pixels in the recorded renderer. The standalone PDF and the ZIP member are identical.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Distributed | 314,171 | `2d7ccc3936f5a62497f6f96aa874fb4fa241ecc65ac56e89007bbcd9b672826e` |
| Typeset A and B | 264,898 | `674598c831e48406fcea84d484306113842cb23c345ce9b856d6aadbb9df024a` |

The distributed PDF MD5 for deposit comparison is `e9bddc3808be34ccfcbd9338b56eef71`.
