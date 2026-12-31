# Generative Structural Theory v3.159 — The 48 Real Classes of the All-Even Profile for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 27 December 2026  
DOI 10.5281/zenodo.25656491

The English paper `GST_v3.159_EN.pdf` has 36 pages, seven sections, five theorems and 84 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for preprint metadata and the three direct references.

## Results and scope

- **Theorems 1 and 2, pp. 5–13.** For 000002222222220, three involutions exclude a zero quartic invariant. A rational plane sextic and the parity of intersection numbers classify dependent triples of quadratics. There are twelve such classes. Together with [1, Theorem 2] this gives all 48 labelled real classes in (82). The quartic invariant is positive and all roots are simple. None of the 48 classes is rational.
- **Theorem 3, pp. 14–18.** Profile 000002122322220 has exactly four labelled real classes, two rational and two of minimum degree three. Equation (46) lists their masks. The contact and noncontact cases are separate. In the latter the two special lines are handled before any corresponding factors are discarded.
- **Theorem 4, pp. 19–28.** Profile 000000223221222 has four labelled real classes under independence of the three quadratics in order 34512. The exclusion at real multiplicity two holds without that assumption. Dependent triples at other real multiplicities are left open.
- **Theorem 5, pp. 29–33.** The projections for 110000031232212 and 110000013122223 each have three complex classes, one real class and no rational class. The real classes have sixteen real roots each. Their minimum common coefficient field degree is nine by the argument on p. 34.

| Coefficients | Candidate profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 53,644 | 43,459 |
| Rational | 950 | 53,603 | 43,437 |

These are candidate counts after necessary tests. The universe consists of 964 profiles and 62,232 masks before filtering. For Theorem 4 only mask 255 is deleted. All other masks for that profile are retained in both lists. The 24 remaining candidates at two comprise thirteen profiles with two linear factors, and eleven with a linear and a cubic factor. All have mask 255. The minimum is still between two and eight. The general cases of two, four and six are open. Of the 32 projections, fifteen have been classified. The seventeen remaining octics account for 307 masks in 237 orbits at real multiplicity twelve.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.159_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers all 36 files except itself. Replay checks the manifest, optionally checks all 37 files against the ZIP, then runs the twelve scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `zero.py` | Pencil identities, the free orbit pairings and the incompatible coefficient conditions. |
| `dependent.py` | Sextic parametrization, singularities, residual square conditions and elimination in the conic family. |
| `depclasses.py` | Both signs and both real embeddings, split gcds, primitivity, all ten products and Sturm counts. |
| `unequal.py` | Noncontact interpolation, special lines, both resultant projections, exact factorizations and linear gcds. This is the longest check. |
| `unequal_classes.py` | Contact bases, rational and cubic reconstructions, invariant, splits and all four masks. |
| `asymmetric.py` | Four prescribed factors, real and unit-circle tests, descent and both quadratic embeddings. |
| `collision.py` | The double and triple node cases of Theorem 4. |
| `flat.py` | The zero case of Theorem 4 with zero to three poles and additive interpolation. |
| `pure.py` | Elimination, reconstruction and signs for the first octic in Theorem 5. |
| `second.py` | Lexicographic basis, reconstruction and signs for the second octic. |
| `counts.py` | All 120 permutations, stabilizers, fixed point counts, pending octics and the minimum list. |
| `documents.py` | Bilingual displays, metadata, PDF text and structure, five data files and optional render comparison. |

In (43) the script `unequal.py` uses exact integer evaluations of the Sylvester determinants. The interpolation bounds give 1,445 and 1,825 evaluations in case I and 5,262 and 4,873 in case II. The script computes the gcd over the integers, compares its complete factorization up to scale, checks both divisions and verifies that the quotients are coprime over the rationals. Their degrees are 780 and 1,140 in case I and 3,803 and 3,408 in case II.

These checks cover the calculations described in the proofs. The group action, geometric multiplicities, class equivalence and field minimality also use arguments in the text. The earlier theorems used in the paper are inputs to this replay.

## Data and dependencies

Four tables are byte copies from `GST_v3.158_distribution.zip`, SHA-256 `3ba58a43ddfb99bee5ed9fc80fbf1cc0a6849e654eb399df679f02c5bc5bde40`. The prior sign flags and classifications are inputs. The new table is `data/minimum159.txt`.

- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the previous 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.
- `data/minimum158.txt` gives the 26 prior orbits in the same format. The last column lists the two real splits and their multiplicities.
- `data/minimum159.txt` gives the 24 remaining orbits after Theorems 3 and 4 in the same format.

## Typesetting and PDF comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798329600, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.159_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.159_EN.pdf ../B/GST_v3.159_EN.pdf
~~~

Every external PDF must match the original two-pass TeX hash. The check also compares the extracted text and RGB renderings at 100 and 200 dpi against the distributed PDF for all 36 pages. With a different TeX installation, omit `--strict` to test the text and renderings separately from binary identity.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `43a15bb0a2cb9cdd0629e480e1e0be02c9fce21290de2a0e795a2b1088986941` |
| Distributed PDF, including provenance metadata | `bb698f05ba7d433390cb34d1e666919e78e44cf655c52f9459033592726a1c4c` |

The standalone and enclosed copies of the distributed PDF are byte-identical.
