# Generative Structural Theory v3.160 — Three Exclusions at Real Multiplicity Two and Two Octic Projections for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25656501

The English paper `GST_v3.160_EN.pdf` has 29 pages, seven sections, five theorems and 68 numbered displays. Its source is `paper.tex`. The Japanese proof is `PROOF_ja.md`. See `ZENODO.md` for the metadata and three direct references.

## Results and scope

- **Theorem 1, pp. 3–4.** For three quadratic factors X and three quartic products W on the indicated pairs, only two profiles occur up to relabelling. This completes the classification of 000000223221222. Its four labelled real classes have minimum coefficient field degree two.
- **Theorem 2, pp. 5–12.** If the product of the three X factors has degree five and only pairs other than 45 are allowed, 000002122320222 and 000002232122220 exhaust the possibilities up to relabelling. The labelled real classes in (26) all have minimum degree three. The real root counts are 16 and 18 in the first profile, 12 and 12 in the second. All four can be defined together over a field of degree nine.
- **Theorem 3, pp. 13–18.** The profile 200002222232100 has five complex classes with group S5 and minimum field degree five. Its unique real class has 14 simple real roots, with nonreal pairs only at 13 and 25. Of 217 prior masks only 132 survives over the reals. None survives over the rationals.
- **Theorems 4 and 5, pp. 19–26.** The octics for 111002001123123 and 111002001233112 have nine and six complex classes, three and two real classes, and no rational class. One class from each profile requires minimum coefficient field degree 54 together. With one class of Theorem 3 as well, the minimum is 270.

| Coefficients | Candidate profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 52,742 | 42,745 |
| Rational | 944 | 52,688 | 42,712 |

These are counts after necessary tests. Among the 21 profiles remaining at two, thirteen have no cubic factor and eight have a cubic factor. The minimum remains between two and eight. The cases of two, four and six remain open in general. Fifteen of the 25 octics are still unclassified. At real multiplicity twelve they give 294 masks in 224 orbits.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.160_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers all 27 files except itself. Replay checks the manifest, optionally checks all 28 files against the ZIP, then runs the seven scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `balanced.py` | Degree patterns, the zero value of B, reciprocal parameters and the masks for the completed profile. |
| `vertex.py` | Contact, the octic square, both exceptional ratios, maximal minors, cubic fields and all four reconstructions with both signs. |
| `definite.py` | Residual degrees at all nine products, split 12, the quintic parametrization, exact elimination, all lifts, gcd degrees, reconstruction, real isolation and discriminant square classes. |
| `nonic.py` | Octic of Theorem 4, including the degree-nine polynomial, all lifts, modular factors and real masks. |
| `sextic.py` | Octic of Theorem 5, including the singular system, the degree-six polynomial, exact reconstruction and real masks. |
| `counts.py` | All 120 label permutations, stabilizers, Burnside checks, pending projections and minimum profiles. |
| `documents.py` | English and Japanese displays, bibliography, six data files, PDF text and optional render comparisons. |

In `vertex.py` the Python row index i is m minus one. The polynomials F, G, H are D1, D2, D3 of (24). Row numbers in (22) and (23) start at zero. The coefficient line in each reconstruction lists l1 through l5 divided by l2. Only the sign in (26) gives the indicated labelled profile. The other sign is checked with the exchanged working labels.

These checks cover the calculations described in the proofs. The group action, geometric multiplicities, class equivalence and field minimality also use arguments in the text. The earlier theorems used in the paper are inputs to this replay.

In definite.py the ordered list fields gives the factors Q1, Q2 and Q5 with the corresponding S, Y and t as rational polynomials in T. The calculations use the full quotient by H, including the case of a multiple root. The four nonzero forms in (30) and (31) are reconstructed in the coordinate x of Section 4. The root of split 34 is at infinity.

## Data and dependencies

Five tables are byte copies from `GST_v3.159_distribution.zip`, SHA-256 `0df51630bc2ff62fe67884839dd88c1da7836fcfe09b0dd85164b6c4ee38841a`. The prior sign flags and classifications are inputs. The new table is `data/minimum160.txt`.

- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the previous 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.
- `data/minimum158.txt` gives the 26 prior orbits in the same format. The last column lists the two real splits and their multiplicities.
- `data/minimum159.txt` gives the 24 orbits at the end of v3.159.
- `data/minimum160.txt` gives the 21 remaining orbits after Theorems 2 and 3 in the same format.

## Typesetting and PDF comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.160_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.160_EN.pdf ../B/GST_v3.160_EN.pdf
~~~

Every external PDF must match the original two-pass TeX hash. The check also compares the extracted text and RGB renderings at 100 and 200 dpi against the distributed PDF for all 29 pages. With a different TeX installation, omit `--strict` to test the text and renderings separately from binary identity.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `28403b3068f17245e2a79ab64126a7466fc9edd58b171c53affef20a140530ff` |
| Distributed PDF, including provenance metadata | `dd36354bf334ae9134630097bf11df93bad2cc70c1a1a4925f20d5b5833ab25a` |

The standalone and enclosed copies of the distributed PDF are byte-identical.
