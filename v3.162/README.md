# Generative Structural Theory v3.162 — Projective Rigidity of Split Directions and Three Exclusions for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25656528

The English preprint is `GST_v3.162_EN.pdf` (25 pages, six sections, six theorems and 54 numbered displays). Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`. The deposit metadata and three direct references are in `ZENODO.md`.

## Results and scope

- **Theorems 1 and 2, pp. 3–5.** Among the 32,768 subsets of the split configuration, 7,872 force every projectivity carrying them into the configuration to come from a permutation of labels. Every one of the 964 profiles has a rigid subset of size six. For odd degree n, four independent differences and a triple-product gcd of degree 2n imply rigid support.
- **Theorems 3 and 4, pp. 6–12.** For 000003222222120 the split factors 23, 13 and 12 have two, two and three distinct real roots, respectively. For 000002232210222 the quadratics 34 and 13 each have two distinct real roots. These give bounds of eight and six including the remaining odd factors.
- **Theorem 5, pp. 13–17.** In 000002322212022 the three quadratics 25, 15 and 12 cannot all be definite. Total real multiplicity is at least four. A double root counts twice.
- **Theorem 6 and (51), pp. 18–22.** The octic 211001122001223 has nine labelled classes with Galois group S9. The unique real class has mask 8, sixteen real roots and minimum coefficient field degree nine. Joint degrees with the two classifications of v3.161 are 1,224 for one class from each profile and 3,525,120 for all nine real classes.

| Coefficients | Candidate profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 49,912 | 40,603 |
| Rational | 941 | 49,853 | 40,566 |

Of the original 62,232 allocations, the remaining counts at two, four and six are 15, 182 and 1,208. All three existence questions remain open. The general minimum lies between two and eight. The three exclusions at two are necessary conditions for the corresponding profiles. Only the octic is completely classified here. Thirteen octics on the inherited list remain open.

The counts use the earlier exclusion theorems and tables as inputs. Replaying the computations checks finite identities and enumerations. The text supplies the deductions concerning projectivities, intersection multiplicities, real structures and coefficient fields. Earlier proofs are outside the scope of this replay.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.162_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers the other 29 files. Replay checks the manifest, optionally checks all 30 files against the ZIP, then runs the six scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `rigidity.py` | All frames, eight minimal and five maximal representatives, finite covers, all subsets and the six-point tests. |
| `cubic.py` | Sextic substitution, node factors, cubic restrictions, rank tests, real discriminant signs and contact systems including both tangencies. |
| `rows.py` | Interpolation at three nodes with multiplicities, exact divisions, resultants, the common curve, residue fields and signs. |
| `octic.py` | The degree-nine equation, exceptional factors, unique lifts, reconstruction, all splits and products, signs, field calculations and 900 instances of (51). |
| `counts.py` | Inherited counts, stabilizers and Burnside checks, four new tests, all allocation counts and the new list at two. |
| `documents.py` | Paired displays, profile strings, metadata, ten data tables, PDF extraction and optional rendering checks. |

### Calculation notes

The basis order for the cubic is (17). The script uses zero-based column numbers and sets the second binary variable to one, retaining the homogeneous degree when counting powers at infinity. Before normalizing the quartic in (16), the script checks the two relations for a square root with zero constant term. Their resultant in m at n = 1 is −4r(r² − 1)²(3r − 1)². The case n = 0 is checked separately. In the contact calculation the tangent conditions at the first and second vertices remove the coefficients of x²y and y²z, respectively.

In `rows.py`, cases 1, 2, 3 are A, B, C of (27). Styles 1 and 2 choose f or g in the middle row of (30). For interpolation of a resultant of bidegrees (u,v) and (w,z), the degree bound in the retained variable is uz + vw. The code uses that bound plus one integer samples and restores the original Sylvester sizes at leading coefficient drops. The symbol z in the log of the ordinary cases denotes the univariate parameter r. The last row of (27) has a double ordinary node with a separate simple contact. For the two quadratic exceptions in the middle row of (34), the checks distinguish a forbidden factor after both lifts from the earlier exclusion k = 0. At k = −1/2 in (36) the two monic gcds have double roots −1 and 1/2, respectively. This script can take appreciably longer than the other checks.

In `octic.py`, the first elimination uses scaled forms as documented in the source. All scales removed there are units under (42). The verification of the resulting classes uses unscaled forms over the field defined by the nonic. The trace polynomial used in the disjointness test is from (41) of v3.161.

## Data

The nine inherited tables have been compared byte for byte with `GST_v3.161_distribution.zip` (SHA-256 `eee026209053cc9412c8ae66acfd857c9da810fb33f12f65ff00a7e88f5b4093`).

- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the previous 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.
- `data/minimum158.txt` gives the 26 prior orbits in the same format. The last column lists the two real splits and their multiplicities.
- `data/minimum159.txt` gives the 24 orbits at the end of v3.159.
- `data/minimum160.txt` gives the 21 input orbits and their real splits.
- `data/minimum161.txt` lists the 18 remaining orbits in the same format.
- `data/frames161.txt` has 116 rows. Columns give the profile, lexicographically first ordering, degree of a, number of real masks in v3.160 and number surviving this individual test. Simultaneous tests are computed by intersection.
- `data/trace161.txt` gives all 18 integer coefficients of (41) in v3.161 in descending order.
- `data/minimum162.txt` lists the 15 remaining profiles at two. Its columns give the profile, representative mask, orbit size and real splits with multiplicities.

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.162_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.162_EN.pdf ../B/GST_v3.162_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 25 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `50eec68f065278182e56ef05efab27023e2969ec8cef2373e0b3d64f09d800af` |
| Distributed PDF, including provenance metadata | `27dbf55045fe29840c3acaf2ea08b9b5ea641bc10f7aaba8327ebf42d9f4bc23` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
