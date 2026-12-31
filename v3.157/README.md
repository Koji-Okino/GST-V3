# Generative Structural Theory v3.157 — A Cube Criterion, Reciprocal Constructions and Two Octic Projections for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 27 December 2026  
DOI 10.5281/zenodo.25656460

The English paper `GST_v3.157_EN.pdf` has 23 pages, seven sections, four theorems and 64 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. The deposit metadata and three direct references are in `ZENODO.md`.

## Reading the results

- **Sections 2 and 3.** For 220000222222011 at real multiplicity two, (3)–(8) reduce the problem to a normalized quartic and a cubic. The reconstruction gives at most one nonic and scalar for each input. The two exchange symmetries are excluded. Existence remains open.
- **Section 4.** For 000002222222220 both candidate orbits at two force independence of the three quadratics at 23, 13 and 12. The argument includes a real double root.
- **Section 5.** Equations (28)–(35) cover the reciprocal tests without contacts for independent quadratics and positive invariant. The two examples have 14 and 18 simple real roots, with minimum coefficient field degree three for each example. For invariant one, (36)–(44) allow all contacts under independence and impose no reciprocity. The twelve labelled real classes have eight simple real roots each. The twelve masks form one orbit. Use (41), (37), (29) with A = B = 1, then (42) and the last line of (34). The field is Q(√105). At real multiplicity two the invariant must be positive and different from one, and the three scales satisfy t₂² ≠ t₁t₃.
- **Section 6.** The profile 110002011333111 has no complex class. The profile 111102000223122 has ten complex classes with labels fixed, no real class, minimum coefficient field degree ten and normal closure group of order 3,840. The calculation allows multiple split roots at the outset.
- **Section 7.** Both octic profiles leave the real and rational lists, removing 59 allocations in 36 orbits. Five of 25 octics have been classified.

| Coefficients | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 54,376 | 43,675 |
| Rational | 954 | 54,363 | 43,662 |

These are candidates surviving necessary tests. At degree 18 the known real multiplicities are 8, 10, 12, 14, 16 and 18. The cases 2, 4 and 6 remain open. At two there are still 36 allocations in 29 orbits on 28 profiles. The new restrictions within specific profiles do not justify removing those orbits.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.157_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers all 26 files except itself. Replay checks the manifest, optionally checks all 27 files against the ZIP, then runs the eight scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `cube.py` | Verify the eight vertices, the two real marks, the quartic product, the sign formulas and the moment calculation. |
| `symcube.py` | Check the interpolation, denominators, two square conditions and the resultant (16) excluding the exchange symmetry. |
| `even157.py` | Compute the reciprocal sextic, eliminate its square conditions, check collisions, reconstruct all four surviving records and verify both inverse pairs, the denominators in (34), real allocations by sign changes and Sturm counts, the fields and the scale identity after (29). |
| `contact.py` | Interpolate homogeneous values, including zeros and poles, for all four contact counts. Check (39)–(44) by exact elimination and arithmetic in the quadratic field. |
| `octic.py` | Compute the two linear conditions on the first profile and the obstruction (50). |
| `decic.py` | Check the eight exceptional cases, elimination, the two nonzero values of R after (62), reconstruction, all split orders, no real embedding and the three modular cycle types. |
| `counts.py` | Recover the octic orders, recompute stabilizers and Burnside counts, update both lists, and verify the minimum candidates and the twelve masks. |
| `documents.py` | Match numbered displays and check the metadata, input hashes, typeset constants, PDF structure and reproduction command. |

The proofs also use arguments in the paper, including the rank and order arguments, descent of coefficients and the group action. Replay checks the indicated computations.

## Data and dependencies

The three inherited tables are byte copies from `GST_v3.156_distribution.zip`, SHA-256 `0f128029561e8bded9b72433341909587fdccf0eb6cde879d61cc2bc372f5f7e`. Prior sign flags and earlier classifications are inputs. The proofs of prior theorems, including the quadric exclusion, are used as cited.

- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.

## Typesetting and PDF comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798329600, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.157_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.157_EN.pdf ../B/GST_v3.157_EN.pdf
~~~

Every external PDF must match the original two-pass TeX hash. The check also compares the extracted text and RGB renderings at 100 and 200 dpi against the distributed PDF for all 23 pages. With a different TeX installation, omit `--strict` to test the text and renderings separately from binary identity.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `5e9ffef2059eb0a1581311b369d967acf8981d874450e3da988fdb495c0e3f74` |
| Distributed PDF, including provenance metadata | `2c7e05ee5e417cdacf85d0d90087e33a06fba8f73e52be6ac61a4c5c1d8ebb8a` |

The standalone and enclosed copies of the distributed PDF are byte-identical.
