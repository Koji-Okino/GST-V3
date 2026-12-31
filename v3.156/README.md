# Generative Structural Theory v3.156 — Twelve Real Roots and Three Octic Projections for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 27 December 2026  
DOI 10.5281/zenodo.25633704

The English paper `GST_v3.156_EN.pdf` has 15 pages, seven sections, three theorems and 46 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. The deposit fields and two direct references are in `ZENODO.md`.

## Results

Section 2 gives a common coordinate for the 25 octic entries in the supplied projection table. The three profiles with a single candidate allocation at real multiplicity 12 are classified in Sections 3–5. Classes are counted with labels fixed. The coefficients can be taken in the indicated minimum degree for each class, with a choice of embedding.

| Profile | Center | Real classes | Complex classes | Minimum degree | Group | Real root counts by class | Real masks |
| --- | ---: | ---: | ---: | ---: | --- | --- | --- |
| 210001121011323 | 2 | 4 | 16 | 16 | S16 | 12, 18, 16, 16 | 19, 0, 4, 4 |
| 100000131321321 | 1 | 1 | 3 | 3 | S3 | 16 | 8 |
| 100000311321321 | 1 | 0 | 0 | — | — | — | — |

For twelve simple real projective roots use (8)–(12) with 63/100 < x < 64/100. The three nonreal conjugate pairs occur on splits 1, 14 and 45. There are eleven simple finite real roots and one simple real root at infinity. All four real embeddings give squarefree gcds. Two different classes produce the same mask 4.

Section 6 treats the all-even profile 000002222222220. Its two candidate orbits at real multiplicity two are represented by 35:2 and 23:2. Theorem 3 imposes a nonzero quadric coefficient over the complex numbers and a positive quartic coefficient at real multiplicity two, allowing a double root. The argument for bidegree (4,5) uses the residual curve calculation of v3.144 and extends the specialization step to a diagonal pair. This part of the proof is mathematical. The code checks the new modular calculations and algebraic identities.

Section 7 counts surviving candidates after the previous filters and the three classifications.

| Coefficients | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 963 | 54,435 | 43,711 |
| Rational | 956 | 54,422 | 43,698 |

At degree 18 the real multiplicities 8, 10, 12, 14, 16 and 18 are attained. The minimum is between two and eight, inclusive. Multiplicities 2, 4 and 6 remain open. At two, the 36 masks in 29 orbits across 28 profiles remain candidates. Further questions include the other 22 octics and rational attainment of 18 real roots.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.156_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers all 23 files except itself. Replay checks the manifest, optionally checks all 24 files against the ZIP, then runs the six scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `construction.py` | Start with the printed integer coefficients and verify the two realized profiles by exact field arithmetic. Check primitivity, all ten products, the gcd, the order at infinity, all split factors and the real allocations using rational bounds. |
| `eliminate.py` | Reconstruct (19)–(21), verify the Sylvester determinant and the linear gcd in the number field, and factor modulo three primes. Check the two scalar substitutions giving the cubic and the linear compatibility tests excluding III. |
| `shifted.py` | Independently compute a second resultant for I before the affine scaling. Reconstruct the tuple with another degree-sixteen generator and repeat the gcd and sign checks. Here v denotes t of (6), y is its value on split 15, z is y minus its value on split 12, u = v − y and p is y minus its value on split 13. Thus s = u/z, x = p/z, w = y/z and h = 1/z. This script uses its own integer lists. |
| `quadric156.py` | Build both orders of the nine marks modulo 10009. Verify the ranks, the two cubic discriminants and their derivative gcd degrees. Check the determinant and the split and elimination identities of Section 6. |
| `orbits156.py` | Enumerate all 120 permutations and stabilizer actions, check the orbit counts also by fixed points, normalize the 25 octics and compare the 29 minimum candidates. The output gives each order iXYZ0, the six weights in the zero-height column and the four forced degrees. |
| `documents.py` | Compare the 46 bilingual displays, abstract, metadata, references, PDF links, bookmarks, equation numbers, totals and command. Compare (8) in the source and PDF with all 35 input integers and check the three inherited table digests. |

## Data and dependencies

The three inherited tables are byte copies from `GST_v3.155_distribution.zip`, SHA-256 `8df28bd6d3ce7a4f6af4f4e43805627052838d385c23ee3e1b3ddf904dba3ad4`. The enumerations use the earlier sign flags and classifications as inputs. The replay does not reproduce the proofs of those filters or the residual curve calculation of v3.144.

- `data/coefficients.txt` contains the new rows m, n and l of (8) in descending powers, with 17, 9 and 9 coefficients.
- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.

## Typesetting and PDF comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798329600, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.156_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.156_EN.pdf ../B/GST_v3.156_EN.pdf
~~~

Every external PDF must match the original two-pass TeX hash. The check also compares the extracted text and RGB renderings at 100 and 200 dpi against the distributed PDF for all 15 pages. With a different TeX installation, omit `--strict` to test the text and renderings separately from binary identity.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `30c3a8cfe3f7411e5ca83016731fae11fd16cb4f0cbba0755e299cda001676aa` |
| Distributed PDF, including provenance metadata | `5b7ef8430cfb2bd9d019eb2ca2e8bc8883ab9ec5a9bfe7444674ce628fe72515` |

The standalone and enclosed copies of the distributed PDF are byte-identical.
