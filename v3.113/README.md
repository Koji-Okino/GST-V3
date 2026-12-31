# Generative Structural Theory v3.113

**Fifteen Moving Roots for Five Binary Forms of Degree Nine**  
Koji Okino · SD Lab LLC · Preprint · 22 December 2026  
DOI 10.5281/zenodo.25476422

## Results and scope

Under (1), suppose the normalized coefficient field has transcendence degree one over the rationals. Theorem 1 gives nineteen simple split roots, of which fifteen or sixteen move. The last fourteen-root vector of v3.112 is excluded by a pole argument and again by real interpolation. The latter proof also shows that at least one of N and O has no real root for any movement count under these hypotheses.

Among the 48 signed rows, only rows 39 and 48 mark both N and O. Removing them leaves 46. For exactly fifteen moving roots, the remaining six vectors in three reflection classes give 160 necessary vector and signed-row pairs. These counts make no claim of existence.

Sections 7–9 require no transcendence hypothesis. They give B = 16,308 and bounds of 57,078 per tangent fiber, 48,924 at level one and 16,308 per pencil fiber. The bound of 73,386 on the entire normalized labelled real set assumes finiteness.

## Contents

- GST_v3.113_EN.pdf is the English preprint. Its source is paper.tex. PROOF_ja.md contains the Japanese proof. The two texts share nine sections and the same 77 numbered displays.
- ZENODO.md gives the metadata. REVIEW.md explains the scope of record 128 and the additional arguments and computations in this release.
- The code, data and results directories contain all inputs for the replay, including the two certificate families. SHA256SUMS.txt covers the other 41 files in the archive.

## Verification

Extract the ZIP intact. From the extracted root, run the commands below, using an unoptimized interpreter. The reference environment was Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6. The graph uses exact integer and rational arithmetic. The PDF tests use PyMuPDF, including for metadata, section bookmarks, page numbers, equation numbers and link targets. The boundary script imports the original model in degree112.py, which also imports NumPy. On platforms with RLIMIT_AS the programs lower the current soft limit to at most 27,500,000,000 bytes. Run one at a time. On other platforms use an equivalent external limit.

```sh
python -B code/manifest.py ../GST_v3.113_distribution.zip
python -B code/replay.py
python -B code/pdf_check.py
```

The ZIP argument to manifest.py is optional. The manifest covers all files except itself. The optional argument to replay.py is the directory containing GST_v3.112_distribution.zip. With that argument the program compares six files to the archive and checks its SHA-256. Without it the local copies are checked against data/source_sha256.txt. The reference archive is the final v3.112 with the correction to its (50). All commands are offline.

Replay regenerates two TSVs in a fresh temporary directory and compares eight logs. The ray enumeration is the longest step. Exact output comparison of symbolic expressions can depend on the installed SymPy version. If a comparison fails, run that module directly and compare its output to the corresponding file under results.

| Command after python -B | Content |
| --- | --- |
| code/graph113.py NEW_DIRECTORY | 63 coordinates, 35 nonzero input rows with repetitions, 451 to 183 to 161 columns, all neighborhoods, all 54 tuples |
| code/reductions.py | Equations (22)–(29), five expansions, five rational Gröbner checks |
| code/reductions.py --identities-only | Same expansions without Gröbner bases |
| code/order113.py | 577 sign lists, 14 assignments, reflection, six exact sign certificates |
| code/candidates.py | 48 original signed rows, 46 remaining, six vectors in three classes, derived bounds |
| code/boundary113.py | Local chart identities, codimensions, transverse ranks, Taylor coefficients, degrees and lengths |
| code/controls.py | Rational coefficient convolution and mutation tests |
| code/supplement.py | Derivative identity, elimination on the first plane, variable triple at the sample, power series through order four, weights in (77) |
| code/documents.py | 77 matched displays, 9 sections, references and metadata |

## Data conventions

- Columns are zero-based. In columns.tsv the contacts precede the coefficient orders and the eleven row orders. The final field includes the loop. The positive-support bit positions in cases.tsv follow ABFHIJLNOQZPSWV. Z and S have no bit set in the mask. Their separate multiplicities are included as columns. Each pool contains only indices 38 through 60 because columns 0 through 37 have zero coefficient orders. Case E in the file is the first row of (17).
- The arrays in identities.json follow (29). A triple [j, alpha, c] adds c times the monomial with exponent vector alpha to multiplier C_j in (28). The residual equations are indexed from zero, in the order printed in reductions.log. The field `denominator` is the positive integer D_0 in (28). Verification only needs polynomial multiplication and addition over the rationals after the specified linear substitutions.
- The signed-order certificates are indexed by the eight signs of the monic cubic. Each has three arrays of [row, weight] for equalities, strict inequalities and weak inequalities. Number each list from zero. The row generator is system in order113.py. It includes one tautological equality for the comparison of the first available constant value of the third projection with itself.
- In boundary113.py the variables I0 and L0 are X and Y in the paper. The local symbols Z, Zp and D in the program are the three higher-degree forms C, C' and D in (53). Zb and Sb are the homogenizations in (51). Running the inherited degree112.py as a standalone script instead checks the previous version. Its previous bound is used only as a comparison.

## Typesetting and archival comparison

Use pdfLaTeX with the packages in paper.tex, including Palatino, Helvetica, Courier, microtype and bookmark. The two clean builds each have two passes. The directory argument must be new.

```sh
python -B code/rebuild.py ../build113
python -B code/pdf_check.py ../build113
```

The source-date settings and the TeX environment used for the reference runs appear in results/tex_build_A.log and results/tex_build_B.log. Local font, TeX and renderer versions can affect digests. The English PDF in this ZIP was retrieved from the separately saved distribution copy. Its byte representation differs from the native pdfLaTeX output. The two clean typeset files agree byte for byte with each other. With the stated renderer, all 32 pages of the distributed file match both in extracted text and RGB pixels at 100 dpi. The corresponding hashes are in results/pdf_check.json.
