# Generative Structural Theory v3.158 — Two Exclusions at Real Multiplicity Two and a Quartic Field for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 27 December 2026  
DOI 10.5281/zenodo.25656474

The English paper `GST_v3.158_EN.pdf` contains 20 pages, six sections, four theorems and 64 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for the metadata and two direct references.

## Results and scope

- **Theorem 1, pp. 3–6.** In the cube profile 220000222222011, the two possible quartic factorizations lead to a real sign contradiction or to an excluded exchange symmetry. This rules out real multiplicity two without assuming symmetry.
- **Theorem 2, pp. 7–15.** For 000002222222220, the 36-class count requires independent quadratics at 23, 13, 12 and a nonzero quartic invariant. The hypotheses follow from [1] and [2] at real multiplicity two. This gives an unconditional exclusion at two. The nonreciprocal calculation keeps both signs, common residual zeros and all zero pivots. The check of the isolated intersections in (39)–(40) is essential to the projection in (38).
- **Theorem 3, pp. 16–18.** The projection for 110002011131313 has four complex classes, of which two are real. Each class needs degree four. Equations (51)–(60) construct the tuple over the quartic field. In the original order take (H, 0, JZ, JX, JY). The normal closure has dihedral group of order eight.
- **Theorem 4, pp. 19–20.** A realization at two must have 18 simple roots and two different real splits. Each of the 26 remaining profiles has mask 255. Thirteen have two linear factors, and thirteen have one linear and one cubic factor.

| All-even class under Theorem 2 | Real multiplicity | Labelled classes | Minimum field degree | Reconstruction |
| --- | ---: | ---: | ---: | --- |
| Invariant one | 8 | 12 | 2 | [1], (36)–(44) |
| Reciprocal | 14 | 6 | 3 | (46), first row |
| Nonreciprocal with invariant different from one | 16 | 12 | 3 | (45), both orders, up to inversion |
| Reciprocal | 18 | 6 | 3 | (46), second row |

Use (25)–(27) and (47) for the last three rows, then allow all three cyclic positions of the exceptional index. The counts are of tuples up to common scaling and projective changes of source with labels fixed. Several classes can have the same mask.

| Coefficients | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 54,352 | 43,658 |
| Rational | 953 | 54,337 | 43,643 |

These are candidates passing necessary tests. They include the earlier sign restrictions and classifications from [1]. Only the masks at two are removed from the cube and all-even profiles. The new octic retains masks 0 and 15 over the reals and none over the rationals. The general minimum remains between two and eight. Real multiplicities two, four and six remain open. Of the 25 octic projections, six have been classified.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.158_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers all 23 files except itself. Replay checks the manifest, optionally checks all 24 files against the ZIP, then runs the six scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.

| Script | Scope |
| --- | --- |
| `cube158.py` | Check (3)–(19), both products, the opposite signs in Case II, the resultant, the lexicographic basis and the vanishing of the squared sum. |
| `eliminate.py` | Derive the row identities and signed equations, remove only forbidden factors, test isolated intersections, and verify the projection and specialization tables. This is the longest calculation. |
| `classes.py` | Verify the six cubic triples and both signs. Check the fields, inversion, split factors, all ten products, Sturm counts and masks. |
| `quartic.py` | Compute both eliminations, reconstruct over the quartic field, check the splits and products including infinity, isolate the two real roots and verify the Galois group. |
| `counts.py` | Enumerate the 120 permutations and the octic orders. Recompute the filters, Burnside counts, minimum list and both degree patterns. |
| `documents.py` | Check the two proofs' numbered displays, four data files, metadata, typeset constants, PDF structure and reproduction command. |

The proof also uses the arguments in the text, including multiplicities, conjugation and class equivalence. The prior cube criterion and symmetry exclusion, the rank factorization, the reciprocal and invariant-one classifications, and the positivity and independence theorems at two are used as cited. They are outside the scope of the new replay.

## Data and dependencies

The three inherited tables are byte copies from `GST_v3.157_distribution.zip`, SHA-256 `d4111b79d72bcdeb65ef77b3816c4a8c1e519a201c82d394ace886df0d5d2bb6`. Prior sign flags and earlier classifications are inputs. The proofs of prior theorems, including the quadric exclusion, are used as cited.

- `data/allocations152.txt` gives 62,232 rows with the profile, decimal mask, acceptance bit through quadrics and acceptance bit through cubics. Read each profile as a string to preserve leading zeros. Assign one bit per split of weight at least two in the order of (2), starting with the least significant bit. A set bit records a nonreal pair.
- `data/pencils152.txt` gives the profile, center, projection degree, mark weights and inverse pencil degree for each of 32 projections.
- `data/minimum153.txt` gives the previous 29 orbits at real multiplicity two, with profile, least mask, orbit size and multiplicities on the contributing splits.
- `data/minimum158.txt` gives the 26 surviving orbits in the same format. The last column lists the two real splits and their multiplicities.

## Typesetting and PDF comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798329600, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.158_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.158_EN.pdf ../B/GST_v3.158_EN.pdf
~~~

Every external PDF must match the original two-pass TeX hash. The check also compares the extracted text and RGB renderings at 100 and 200 dpi against the distributed PDF for all 20 pages. With a different TeX installation, omit `--strict` to test the text and renderings separately from binary identity.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `9affc3b287265bb915c0253fddc6ab3e45b052bf013e4a30ab006c78edc37002` |
| Distributed PDF, including provenance metadata | `e7c1c6337596e10aafd7ad31d4046f215cabddbd49baee2f6b7ac37f8c344874` |

The standalone and enclosed copies of the distributed PDF are byte-identical.
