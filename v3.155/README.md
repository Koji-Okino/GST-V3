# Generative Structural Theory v3.155 — Ten Real Roots and a Quintic Field for a Septic Projection of Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 27 December 2026  
DOI 10.5281/zenodo.25626571

The English preprint `GST_v3.155_EN.pdf` has eight pages, six sections, three theorems, one corollary and 22 numbered displays. The source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. The deposit fields and the direct reference are in `ZENODO.md`.

## Results and scope

Section 2 gives a construction with ten distinct real projective roots and four nonreal conjugate pairs. The gcd has degree 18 and is squarefree. For the profile 211001021032203 with center 25, the classification gives one real class and five complex classes with labels fixed. Each class determines a quintic field whose normal closure has Galois group S5. The uniqueness of the septic entry refers to the 32 projections in the accompanying table.

Of 41 prior allocations for this profile, only mask 39 occurs over the reals. None occurs over the rationals. The following totals count candidates after applying the earlier filters and this classification.

| Coefficients | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 964 | 54,458 | 43,734 |
| Rational | 959 | 54,449 | 43,725 |

At degree 18 the real multiplicities 8, 10, 14, 16 and 18 have been attained. The minimum is between two and eight, inclusive. The cases 2, 4, 6 and 12 remain open. Further questions include the 25 octic projections in the table and rational attainment of 18 real roots.

## Verification

Extract the ZIP into an empty directory. From that directory run

~~~sh
python -B code/replay.py --full
~~~

For an additional comparison of the extracted files with the archive, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.155_distribution.zip
~~~

No network access or prior ZIP is needed. Keep other files and build products outside the extraction. The manifest covers all 18 files other than itself. The replay checks the manifest, optionally checks all 19 files against the ZIP, then runs the four checks in sequence and compares their complete output with the reference logs. It accepts LF and CRLF line endings in the output. Use a trusted Python environment with assertions enabled. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems that provide RLIMIT_AS. This is a per-process safeguard.

Tested with Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. The replay also passes with the native Python rational backend of SymPy 1.14.0 when python-flint is absent. The two rational coefficient lists in the elimination check use the same fraction format on either backend. Different renderers can affect text extraction and pixel comparisons.

The replay prepends the bundled code directory to the child import path. It preserves nonempty PYTHONPATH entries, resolving relative paths before changing directories. This also works with PYTHONSAFEPATH enabled. To run a single script in safe-path mode, include the absolute path of the code directory in PYTHONPATH for that command. Use UTF-8 for the TeX source and the text files. The replay sets PYTHONUTF8=1 for its children.

| Script | Check |
| --- | --- |
| `direct.py` | Read the four integer matrices from (4), form the five nonics and ten products, compute both gcds and verify simplicity, the order at infinity, the Sturm variations and the modular tests. This computation uses no eliminant. |
| `check.py` | Implement (13)–(17), factor the resultant, recover all 60 matrix entries, test the splits, compute discriminants and check the gcd again. Here X denotes the scalar x and u denotes v in the field computation. The discriminant lists start at the fourth power of x. |
| `count.py` | Apply the inherited filters and mask 39, compute the stabilizers and their orbits, then exclude five profiles for rational coefficients. |
| `documents.py` | Match the 22 bilingual displays, metadata, abstract, reference and input digests. Check the PDF pages, links, section bookmarks, equation numbers, totals and replay command. Optional comparisons are described below. |

## Source tables

The three text tables in `data/` are byte copies from `GST_v3.154_distribution.zip`. Its SHA-256 is `7ab1fc1f478b78e6eac725dc4674566507d6753336b6158316bd33a1c1057cd7`. The proof for the septic profile and the construction in Section 2 use no earlier numerical tables. The count in Section 6 takes the earlier sign tests and classifications as inputs. Their proofs are not repeated.

- `allocations152.txt` contains 62,232 rows. Each row gives the profile, decimal mask, acceptance bit for planes and quadrics, and acceptance bit through cubics. The last bit precedes the later filters. Read each profile as a string so that leading zeros survive. In the order of (2), assign one bit per split of weight at least two, starting with the least significant bit. Each set bit records a nonreal pair.
- `pencils152.txt` gives the profile, center, projection degree, descending mark weights and inverse pencil degree for each of 32 entries.
- `minimum153.txt` gives the 29 candidate orbits at real multiplicity two. Each row lists the profile, least mask, orbit size and real multiplicity on each contributing split. Multiplicity two on one split allows two simple roots or a double root.

## Typesetting and PDF comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798329600, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run the following command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.155_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.155_EN.pdf ../B/GST_v3.155_EN.pdf
~~~

Each external PDF must match the two-pass TeX hash below. The check also compares the extracted text and the RGB renderings at 100 and 200 dpi with the distributed PDF on all eight pages. With a different TeX installation, omit `--strict` to check the text and renderings without claiming binary identity.

| File | SHA-256 |
| --- | --- |
| Two independent two-pass builds, before provenance metadata | `ce4fcb785b04259b72e1d2c4201b1c0819d1f3f89fe9a18665daba498d8f9d5c` |
| Distributed PDF, including provenance metadata | `17c2c5b575cb55df70a2ee4a24f25547815ffd706d1f066d734530879420b541` |

The standalone and enclosed copies of the distributed PDF are byte-identical.
