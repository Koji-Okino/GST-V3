# Generative Structural Theory v3.163 — Six or Seven Split Directions and Two Classifications for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25658278

The English preprint is `GST_v3.163_EN.pdf` (40 pages, six sections, five theorems, one corollary and 83 numbered displays). Its source is `paper.tex`. The Japanese proof in `PROOF_ja.md` uses identical numbered displays. `ZENODO.md` gives the deposit metadata and three direct references.

## Results and scope

- **Theorems 1 and 2, pp. 3–10.** In characteristic zero, if the differences of five primitive binary forms of degree n including zero span four dimensions and the gcd of the ten triple products has degree at least 2n, the supported split directions are rigid. The minimum size of a rigid subset of the support is six, with one exception up to permutations. The seven directions in that exception admit the parametrization (17)–(20). The degree is a positive multiple of four. This determines coordinates in the space of values modulo translation. It does not recover a source coordinate on its own.
- **Theorem 3, pp. 11–27.** Profile 000002223221220 has exactly two labelled real classes. The gcd has eighteen simple roots with sixteen or eighteen real. The same real cubic field is minimal for both. No assertion of completeness over the complex numbers is made for this profile.
- **Theorem 4, pp. 28–34.** Profile 110002011322221 has 24 labelled complex classes defined by irreducible reciprocal polynomials of degrees 18 and 6. The six real classes have masks 1, 1, 18, 34, 0, 0.
- **Theorem 5 and corollary, pp. 35–37.** The two groups are W(B9) and W(D3). Their splitting fields and the normal closure of the cubic field are linearly disjoint as a family. The minimum degree for the six real octic classes is 1728. Adding either or both real classes of Theorem 3 raises it to 5184.

| Coefficients | Candidate profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 49,644 | 40,352 |
| Rational | 939 | 49,579 | 40,310 |

At real multiplicities two, four and six the counts are 14, 177 and 1189 masks. Existence is open in all three cases. The general minimum still lies between two and eight. Two profiles without singleton splits remain at two. Both support all ten pairs. Twelve octics in the inherited list remain open.

The previous papers and the earlier exclusion tables are inputs. The checks reproduce finite enumerations, identities and elimination certificates. The mathematical arguments on maps, multiplicities, real structures and fields are in the text. The replay does not reprove the preceding papers.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.163_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers the other 34 files. Replay checks the manifest, optionally checks all 35 files against the ZIP, then runs the eight scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| `rigid163.py` | Minimal supports from [1], all 32768 subsets, plane covers, exceptional configurations, the differential obstruction, the inverse identities of (16)–(19) and the quartic example. |
| `conic.py` | Symbolic identities in (23), (27), (31) and (42), then the normalization, pullback, minors and cubic factors in (32)–(37). |
| `contacts.py` | The three simple contact cases using [1, (35)–(36)] including both forbidden double roots at k = −1/2 and the common roots in (38). |
| `rows.py` | Ordinary node interpolation, divisibilities, both eliminations, common factors, modular obstruction and final lifts in (39)–(50). |
| `twins.py` | Both reconstructions, descent, discriminant signs and the cubic field invariant in (51)–(53). |
| `octic.py` | Degree 18 and 6 factors, exceptional factors, lifts, divisibilities, specializations, real signs, Galois groups and field degrees. |
| `counts.py` | Inherited tests, 120 permutations, orbit counts and both new classifications in (80)–(83). |
| `documents.py` | Bilingual displays, PDF, bibliography, metadata and all eleven tables. |

### Details of the ordinary elimination

In `rows.py` cases 1, 2 and 3 are A, B and C of (39). The script applies homogeneous evaluation to affine coefficient lists. For (44) a common denominator is the product of the six determinants of the four interpolation points. Common scalar factors are cancelled. In (45) exact division before specialization preserves coincident roots. Every factor removed divides a power of W.

Resultants use integer interpolation with fixed Sylvester sizes, including samples at which a leading coefficient vanishes. For the common factors (47) the routine `exceptional` computes the gcd of the list described on p. 23. It sorts the remaining list by degree in l and stops once the gcd of the resultants already bounds all real candidates by the displayed factors. Real roots are detected by rational isolation. For each small remaining factor the code works in the residue field and then reduces by a lexicographic basis. On the component (3r−1)l² + r−3 = 0 for p₁ all five coefficients of k vanish. The pseudo-remainder of W vanishes there as well. Only p₃ requires the extra test with a nonzero coefficient of k.

For the second cubic in case A of (49), the three quotients have a square gcd in k. At its unique root the five equations have a square gcd in l. The script verifies both gcds in the cubic field and substitutes the unique lift before testing the resultant of the first and third reconstructed factors.

The irreducible degree 112 factor is reconstructed from the two large resultants. Reduction at 47 eliminates all its roots at once. This is a necessary-condition test using leading coefficients that stay nonzero. The mod 47 step and the two octic specializations serve different purposes. For the octic the characteristic-zero identities provide lower bounds and the reductions give the matching upper bounds.

## Data

The ten inherited tables agree byte for byte with `GST_v3.162_distribution.zip` (SHA-256 `6fa1dcf99bb45a56c43a4917e6dee94ca6dc549a22c06b24b33de44fd5d53aa6`).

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
- `data/minimum163.txt` gives the 14 surviving candidates at two after Theorems 3 and 4.

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.163_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.163_EN.pdf ../B/GST_v3.163_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 40 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `6de9ccc6f0bae6f55a75e612e8f1f13c67ee973305beb55a36628fd999f8275a` |
| Distributed PDF, including provenance metadata | `92586ebfdfd25b508b8a42c223c7b8265ac9dfa49ff00e5e33af4f5fab49aff9` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
