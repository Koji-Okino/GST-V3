# Generative Structural Theory v3.166 — A Differential Degree Bound for Five Binary Forms and Recovery from Six Quadratic Factors

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25687292

The preprint is `GST_v3.166_EN.pdf` (34 pages, six sections, six theorems and 65 numbered displays). The source is `paper.tex`. The Japanese proof in `PROOF_ja.md` contains the same numbered displays. Deposit metadata and the two direct references are in `ZENODO.md`.

## Results and scope

- Section 1, pp. 2–11. For nonics at gcd degree 18 fix the labelled split profile, source coordinates and six quadratic divisors on distinct heavy splits. Of the 2,016 choices in v3.165, 1,947 have at most one completion up to translation and common scaling. The other 69 have at most two. The new exclusions of two completions cover 70 cubic and 95 quadratic omissions. No example requiring two completions is known here.
- Section 2, pp. 12–17. At real multiplicity two, the four roots of the second quartic avoid the middle interval for the disjoint profile. For the two profiles in Section 2 the three node factors are recovered by pairwise gcds. The symmetric square condition in (36) has a quotient of degree six or four after dividing by the indicated square.
- Section 3, pp. 18–22. Three parameter polynomials with multiplicities give a joint necessary test. The admissible normalized inputs have Zariski closures of dimension at most four and five respectively, in spaces of dimensions five and six. Two excluded inputs certify properness. The conditions alone do not certify a realization. The labelled bounds twenty and seven use fixed normalized inputs.
- Section 4, pp. 23–29. If the differences span four dimensions, real forms satisfy 3d ≤ 7n − 2. In particular the 31 integer patterns at n = 30 and d = 70 are all excluded. In characteristic zero under the hypotheses of Theorem 5 the degree count for a cubic differential yields g + E ≥ 6. For saturated tuples it follows that g ≥ 6.
- Section 5, pp. 30–32. A real gap g = 2 in rank four requires n ≥ 20. At n = 20 only the two necessary patterns in (64) survive the finite tests. Existence remains open.
- Section 6, pp. 33–34. No further real allocation is removed. Real multiplicities 2, 4 and 6 for nonics at d = 18 and the general rank-four inequality d ≤ 2n remain open.

| Input from v3.165 | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 49,644 | 40,352 |
| Real, at least seven heavy splits | 196 | 20,890 | 15,066 |
| Rational | 939 | 49,579 | 40,310 |
| Rational, at least seven heavy splits | 188 | 20,852 | 15,050 |

The eleven files in `data/` and `results/choices165.tsv` are unchanged from the v3.165 distribution (ZIP SHA-256 `b5cc22f7637048d306e8576cfa6be15965190e8d0f90cd40c0619f52671706a9`). We use the earlier filters and results as inputs. The preprint gives the mathematical proofs. The scripts check the finite enumerations, polynomial identities and specified examples.

## Reading the case lists

Each of `results/choices165.tsv` and `results/choices166.tsv` has one header and 2,016 data rows. Use text columns to preserve leading zeros and label lists. The key is the profile in order (3) and the six observed labels. A choice is counted before quotienting by the profile stabilizer. A bound of one allows zero completions.

The earlier file records the incidence tests and a flag for the 392 choices within the list of fourteen. The new file gives old and new upper bounds, the number of distinct projected points, the maximum number collinear, the number of negative signs in (15) where applicable, and the reason for the bound. A dash means the field is unused. Reasons beginning with `inherited_` keep the previous uniqueness result. The 51 rows marked `all_negative_open` and the 18 marked `eight_points_open` retain the upper bound of two. The scripts regenerate both files and verify every byte. All choices have the uniqueness bound for 160 profiles. The 69 open choices occur in the remaining 36 profiles.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.166_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers the other 36 files. Replay checks the manifest, optionally checks all 37 files against the ZIP, then runs the eight scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| six165.py | Regenerate the v3.165 file, including all 196 profiles, 2,016 choices and 392 choices at real multiplicity two. |
| cubic166.py | Project the remaining 234 choices, verify incidence and cubic ranks, test the signs and line restrictions (16)–(22), and regenerate the v3.166 file. |
| nodes166.py | Check the middle interval identities, degrees, local order patterns and the symmetric square. |
| joint166.py | Test both branches, local lengths and localization. Recover the columns in (44)–(45) from the inputs. Verify (46) by resultants and by six multiplication matrices. |
| field166.py | Check the six block patterns, interpolation identities, frame changes, shift, pole cancellation, reciprocal squares and degree count. |
| gap166.py | Enumerate 60 residual graphs in four orbits, check the degree equations and reproduce (63)–(64). As a control at A = 4, omit only the restriction to one sign at each endpoint of a missing pair and recover 6, 0, 0, 4. |
| counts.py | Replay the inherited allocation counts, including (65). |
| documents.py | Compare the displays, tables, metadata, inherited hashes, record files, PDF text and layout. |

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.166_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.166_EN.pdf ../B/GST_v3.166_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 34 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `07379a30b73e0899fa0bdbd0503af796914e2c14f396f539f6462f45ac721c02` |
| Distributed PDF, including provenance metadata | `345bd398e525dcdb6986cc0d08f8babbfb35aeefa037d3f400a3ba1d62cc3a22` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
