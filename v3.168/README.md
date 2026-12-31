# Generative Structural Theory v3.168 — A Linear Differential System for Five Binary Forms and the Exclusion of Degree 23 at Gap Two

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25687352

The English preprint is `GST_v3.168_EN.pdf` (29 pages, six sections, five theorems and 60 numbered displays). The source is `paper.tex`. The Japanese proof is `PROOF_ja.md`. The deposit fields and three direct references are in `ZENODO.md`.

## Results and scope

- Section 1, pp. 2–7. At gap two in real rank four, three labels determine a two-component differential system. A pole inequality and a finite recovery argument bound the dimension modulo source projectivity by floor((12A − 23)/10), where A is the sum of the five singleton degrees.
- Section 2, pp. 8–10. When the four residual edges meet a common label, matching the four other labels gives a conic identity. In degree 26, the remaining integer patterns I 21122 and III 21212 have dimension bounds five and four. Existence is open.
- Section 3, pp. 11–15. The equality 7n − 3d = 2 requires n ≥ 26. The last two patterns in degree 23 fail a rationality test and a joint polynomial system, respectively. Thus d ≤ 52 at n = 23.
- Section 4, pp. 16–19. For nonics at d = 18 the 18 unresolved choices admit a recovery procedure over a field of degree at most two over the record field. The procedure is conditional on a fixed profile, labels and source coordinates. It includes rejection tests. Whether two distinct completions exist remains open.
- Section 5, pp. 20–28. At total real multiplicity two the dimensions of the normalized inputs for the disjoint and adjacent profiles are at most two and three. Neither profile is decided.
- Section 6, p. 29. The allocation counts and the 1,998 uniqueness bounds among 2,016 choices are inherited. Real multiplicities two, four and six for nonics at d = 18, gap two in degrees starting at 26 and the proposed general bound d ≤ 2n in real rank four remain open.

## Data and exact computations

The eleven files in `data/` and the three tables `results/choices165.tsv`, `results/choices166.tsv` and `results/choices167.tsv` agree byte for byte with the v3.167 distribution (ZIP SHA-256 `e9743db4227396698433d2111a65e93882d60a5fc28b7cd9ee4385eda75e2393`). The earlier theorems, allocation filters and the choice bounds in those papers are inputs. The proof supplies the general arguments. The programs verify specified identities, finite computations and document consistency.

Each choice table has 2,016 data rows. Preserve leading zeros by reading fields as text. The profile order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. The table `results/lifts168.tsv` selects the 18 rows where new_bound in choices167.tsv equals two. Its columns u, a, b, c refer to (33). Each entry in triple_pairs lists pairs of observed splits collinear with the image of a. The fields matched and height_xyz give the chosen four splits and the three coefficients of the linear form in (38). The last flag records agreement at a.

In (60) the restricted rows count the real and rational candidates with at least seven heavy splits. A heavy split has a factor of degree at least two. The real subset has 168, 27 and 1 profiles with seven, eight and nine heavy splits respectively. Choosing six gives 168 × 7 + 27 × 28 + 1 × 84 = 2,016 choices before taking orbits. All 392 choices for the 14 minimum profiles have bound one.

At total real multiplicities two, four and six the inherited counts are 14, 177 and 1,189 real allocations in 14, 142 and 900 orbits respectively. These counts are necessary-condition data. They do not establish existence.

For (26), reduction to the prime field certifies nonvanishing of elements of two quadratic fields with unit denominators. For (31), full column rank modulo 10007 implies full column rank over the rationals. The matrix includes the constant monomial. A common zero over any field of characteristic zero would give a nonzero kernel vector. For (47) and (56), the specializations certify nonvanishing of polynomials and a lower bound on the rank of a Sylvester matrix. Section 5 gives the separate order argument in characteristic zero.

## Six rational records

The function recover in `code/recover168.py` implements Section 4 over the rational numbers. Run Python with the -B option from the extraction root with the code directory on the import path. Supply a profile string from lifts168.tsv and a dictionary indexed by the six observed splits. Each record is a tuple of three exact integers or SymPy rational numbers in ascending powers of t. Choose a chart where no record has a root at infinity. The output is a list of tuples of five polynomials in t, to be homogenized to degree nine. The entry at the last label outside u is set to zero.

The following control has a repeated root at split 13. Its primitive sextic has a squarefree fiber D7 with no rational root. The determinant (39) vanishes identically, so the correct output is an empty list.

~~~python
import sys
sys.path.insert(0, "code")
from recover168 import recover

records = {"13": (0, 0, 1), "14": (-1, 0, 6), "15": (-1, 0, 2),
           "25": (-1, 0, 5), "34": (-5, 0, 18), "45": (-1, 0, 3)}
assert recover("100000222132212", records) == []
~~~

The other controls test coordinate inversion and evaluation over extensions and at infinity with artificial lifts. These checks provide no example of existence.

## Verification

Extract the ZIP into an empty directory and run the following command at its root.

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, use its path.

~~~sh
python -B code/replay.py --full --archive ../GST_v3.168_distribution.zip
~~~

No network access or earlier distribution is required. Keep other files outside the extraction. The manifest covers the other 42 files. Replay checks the manifest, optionally compares all 43 files to the ZIP, then runs the ten checks sequentially and compares their outputs with the logs in `results/`.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| gap166.py | Reproduce the four residual graphs and the inherited integer tests. |
| system168.py | Check the incidence sum in (9) for all 715 multisets, the quotient equation, local matrices, conic identities, counts in (10), (18), (19) and both degree-26 dimension bounds. |
| riccati168.py | Recompute the quartic square conditions, resultant, six ideal memberships and four Hankel determinants. |
| weighted168.py | Construct the eight integer equations and the matrix in (31) and check rank. |
| fiber167.py | Rebuild choices167.tsv from choices166.tsv using inherited results and verify the incidences. |
| lifts168.py | Recover all 18 rows of lifts168.tsv, including the 16 choices with agreement at a. Check the line through c and two observed points in all 18 rows. |
| recover168.py | Run the rational rejection example and auxiliary algebra controls. |
| nodes168.py | Check the disjoint specializations and 48 assignments and the adjacent interpolation at 721 points. Check both coefficient rows in (51) against the affine determinant. |
| counts.py | Recompute the inherited allocation totals and compare the entire set of 2,016 choices with the 196 profiles in (60). |
| documents.py | Check all five theorem statements, bilingual displays, the signs in (51), metadata, numerical tables, inherited data and PDF. |

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.168_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.168_EN.pdf ../B/GST_v3.168_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 29 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `696b25bc13eb3cfa3ad1d5c6b8ac03e179acc2517563a60755f1e2c86cb51bc7` |
| Distributed PDF, including provenance metadata | `db1f30785f8110d3ae4fcda2647dbe52173c941cf8e3576ee58c7c25c8c6cfbf` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
