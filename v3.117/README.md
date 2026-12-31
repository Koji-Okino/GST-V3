# Generative Structural Theory v3.117

**Final distribution** • 23 December 2026 • Koji Okino • SD Lab LLC  
DOI 10.5281/zenodo.25492427

## Reading guide

The English paper and its source are GST_v3.117_EN.pdf and paper.tex. PROOF_ja.md contains the Japanese proof. Both manuscripts have 8 sections and the same 62 numbered displays. ZENODO.md contains the preprint metadata. REVIEW.md documents corrections, the scope of verification and a second elimination for Section 6.

Under the hypotheses of Theorem 1 the normalized coefficients are real algebraic and the normalized labelled real set is finite. Theorem 2 bounds its cardinality by 71,334. The question of existence is open.

## Verification added for the final distribution

The mathematical text of research draft 02 is unchanged. Section 5 treats five double and five simple contacts. In Section 6 the branch u < e, l = e uses x_H = d + u − e < d. The rescaling uses Z(bs)/b² and S(bs)/b². The tests also recompute three orders at the second endpoint, check the normalization inputs on every nine-pole assignment and verify the final contradiction by an alternative resultant and a unit-ideal test.

## Reproduction

Use an unchanged extraction. Run commands from its root. Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6 were used here. Python assertions must be enabled. Use the -B flag to keep bytecode caches out of the archive tree. Run one job at a time, with a combined memory limit of 27,500,000,000 bytes. The checks use a lower per-process limit when inherited. On platforms without RLIMIT_AS, enforce the ceiling at the job or operating-system level.

~~~text
python -B code/manifest.py
python -B code/replay.py
python -B code/controls117.py
python -B code/pdf_check.py
~~~

The manifest covers all files except itself. To compare every member against the original ZIP, give the path to that ZIP as the sole argument to manifest.py. The eight replay jobs check the inherited input against recorded digests, rebuild the common-pole index and compare the new computations against the logs. To check inheritance from the actual release add the directory containing GST_v3.116_distribution.zip as the sole argument to replay.py. The controls reject 17 mutations in a private temporary copy and reproduce all eight logs after restoration.

For two fresh builds, use the following commands with a new directory outside this tree.

~~~text
python -B code/rebuild.py ../build117
python -B code/pdf_check.py ../build117
~~~

The TeX installation used pdfTeX 1.40.26 from TeX Live 2025/dev/Debian with the packages in paper.tex. Each build uses two passes, fixed time and disabled shell escapes. A working pdfLaTeX format and scalable font maps for the listed packages are required. The archived build logs and results/pdf_check.json distinguish the typeset original from the distributed copy. The latter is the separately delivered PDF read back after storage. Their internal bytes differ. All 20 pages agree in extracted text and RGB pixels at 100 dpi. Use the recorded renderer version for the page digests.

The default comparison above requires a match with the archived TeX output byte for byte. To compare text and rendered pages across TeX installations, use the following separate mode.

~~~text
python -B code/pdf_check.py --visual ../build117
~~~

This mode retains the checks on the archived material, the two fresh builds against each other, and all page text and RGB pixels. It prints both binary digests and reports any difference from the archived TeX output. A visual match alone does not establish reproduction of the archived bytes.

## Data and checks

The tables under results retain the row order and one-based identifiers of v3.116. The ten inherited members, including the index log, are listed in data/source_sha256.txt. The v3.116 ZIP itself is external. No earlier distribution needs to be unpacked to run the standard replay.

| File in code | Purpose |
|---|---|
| common116.py | Select 154 of 1,161 assignments, regenerate common116.tsv and compare it byte for byte |
| index117.py | Check reflection, the partition, both endpoint orders, normalization inputs, source rows, layers and strict inequalities |
| pole117.py | Check the 56 assignments, the four input rays and two eliminations in Section 3 |
| normalize117.py | Recover the signs in the eight identities and the two endpoint derivatives in Section 4 |
| nine117.py | Check the 76 assignments, ideal containments, Jacobian kernel and second and third orders |
| last117.py | Check selected coefficients in Section 5, order differences, rescaling, two eliminations and the unit ideal in Section 6 |
| degree117.py | Call four117.py and sigma117.py and compute the two residual contributions and bounds |
| documents.py | Compare the numbered displays, check the corrected passages, references, source digests and metadata |

The input cones.tsv lists one assignment per row. The fields G, K, M indicate zeros in primitive reduction. A following 2 denotes multiplicity two. A dash is empty. A flag is a slash-separated chain of comma-separated row sets, omitting the top set. The ray_ids field points to the 41-column rays.tsv. In common116.tsv, cone_id refers to the original row of cones.tsv and class_id refers to the reflection class within the 154 selected assignments.

The checks reproduce finite computations. The implications for valuations, the passage to finite real sets and the geometric arguments about generic sections and cycles are proved in the manuscripts. Prior theorems and the v3.116 classification are inputs. A successful replay does not constitute an independent proof of all prior results.
