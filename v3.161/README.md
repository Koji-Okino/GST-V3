# Generative Structural Theory v3.161 — Eight Real Roots from Split Degrees and a Reciprocal Octic Projection for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25656511

The English paper is `GST_v3.161_EN.pdf` (21 pages, six sections, five theorems and 50 numbered displays). Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`. The metadata and two direct references are in `ZENODO.md`.

## Results and scope

- **Theorem 1, pp. 3–5.** Either row of (4) forces at least eight distinct real projective roots. Three profiles leave the list at real multiplicity two. The remaining 18 profiles have at most unit weight on every singleton split.
- **Theorem 2, pp. 6–7.** For 200002222021212 and 200002222221210, definiteness at 1, 24 and 34 forces two distinct real roots at 14. The remaining 69 masks for each profile are candidates.
- **Theorem 3, pp. 7–10.** The middle profile 200002222032102 has four labelled classes over the complex numbers. Both real classes have 16 real roots and mask 64. The quartic has group S4.
- **Theorem 4, pp. 11–16.** The octic for 210001222011222 has 34 labelled complex classes. Its six real classes give masks 0, 0, 32, 32, 16, 16 in order of increasing parameter. The exchange of labels 4 and 5 acts by inversion.
- **Theorem 5, pp. 17–18.** The reciprocal polynomial has group W(D17). A field defining one class from each of Theorems 3 and 4 needs degree at least 136. For all eight real classes the degree is at least 391680. Both bounds are attained.

| Coefficients | Candidate profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 50,299 | 40,904 |
| Rational | 942 | 50,241 | 40,868 |

The remaining counts at two, four and six are 18, 197 and 1253 allocations. The minimum remains between two and eight. Fourteen octics remain open. The earlier results on signs, classifications and the starting lists are inputs. The arguments about equivalence, signs, Galois groups and minimality also require the proofs in the paper.

## How to read table (48)

Apply the tests in the printed order. Count an allocation or orbit at its first rejection. In each field the 149 allocations in 134 orbits rejected twice all fail row I. Of these, 105 allocations in 105 orbits also fail Theorem 3, 27 in 17 orbits also fail Theorem 4 and 17 in 12 orbits also fail Theorem 2. No allocation fails three tests.

The 120 permutations of the five tests leave the same sets of candidates. In 30 orders row I precedes Theorems 3, 4 and 2. Precisely these orders reproduce the counts attributed to each test in (48). This calculation is separate from the 120 permutations of the five labels used to enumerate frames.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.161_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers all 30 files except itself. Replay checks the manifest, optionally checks all 31 files against the ZIP, then runs the seven scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `splits.py` | The six products, identity (7), 964 profiles in all 120 orders, 116 rows and the octic projection. |
| `slope.py` | The two outer rows of (8), congruences, signs and both slopes in (14). |
| `quartic.py` | Identities (11) and (18)–(23), three exceptional values, both quartic fields, split divisors and signs. |
| `octic.py` | The four minors in (39), resultants and exceptions, lifts, field operations, divisibility, specialization and masks. |
| `fields.py` | Trace and reciprocal coefficients, roots, modular degrees, discriminant characters and field degree arithmetic. |
| `counts.py` | Inherited ledger, complete stabilizers, Burnside checks, all 120 orders of the five tests, current masks and the list at two. |
| `documents.py` | Parallel displays, metadata, nine tables, PDF text and optional rendering comparisons. |

The octic calculation uses lexicographic order in t, v, x, k, j, w. In `octic.py` the variable q denotes the polynomial modulus and Q is the factor q of (28). In `quartic.py` the letter l denotes the slope of L. The row condition in `counts.py` uses degree 2 for row I and 1 for row II, referring to the first column of (4).

## Data

The six tables inherited from `GST_v3.160_distribution.zip` have been compared byte for byte. The previous archive SHA-256 is `5e9463eb53271d1313f28c8e4a9a453d427268f61716bcde08e232789c8a1875`.

- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the previous 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.
- `data/minimum158.txt` gives the 26 prior orbits in the same format. The last column lists the two real splits and their multiplicities.
- `data/minimum159.txt` gives the 24 orbits at the end of v3.159.
- `data/minimum160.txt` gives the 21 input orbits and their real splits.
- `data/minimum161.txt` lists the 18 remaining orbits in the same format.
- `data/frames161.txt` has 116 rows. Columns give the profile, lexicographically first ordering, degree of a, number of real masks in v3.160 and number surviving this individual test. Simultaneous tests are computed by intersection.
- `data/trace161.txt` gives all 18 integer coefficients of (41) in descending order.

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.161_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.161_EN.pdf ../B/GST_v3.161_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 21 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `39448b0cc02267c00e2b7bd48194e67c77fda526af9bd303370d0d426ca63ddf` |
| Distributed PDF, including provenance metadata | `5868ad630717c8d0382feb4954858d1ddc5d9e84cb46655ebf47f5a0683d8afd` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
