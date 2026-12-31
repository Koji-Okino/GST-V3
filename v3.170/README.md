# Generative Structural Theory v3.170 — Rigidity at Gap Two and Unique Recovery of Five Binary Nonics from Six Quadratic Records

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25687394

The English paper is GST_v3.170_EN.pdf (40 pages, seven sections, six theorems and 74 numbered displays). Its source is paper.tex. PROOF_ja.md is the Japanese proof. ZENODO.md contains the deposit fields and five direct references.

## Results and scope

- Section 1, pp. 2–7. The image dimension bound comes from the contact calculation (6)–(9). At real gap two there are finitely many classes in any fixed degree, modulo common translation, scaling and source projectivity. Reducedness refers to the marked incidence with fixed multiplicities after fixing three distinct roots.
- Section 2, pp. 8–10. The two signed residue sums coincide. Two disjoint pair functions with the stated residual data suffice for recovery from the signed singleton factors.
- Section 3, pp. 11–14. The three necessary patterns in degree 32 each have dimension at most zero after normalization. The 17 charts use seven root coordinates and a triangle matrix with 198 rows and 14 columns. The Bézout number is an upper bound. Existence in these charts and the inequality 3d ≤ 7n − 3 in all degrees remain open.
- Section 4, pp. 15–23. Row 4 of lifts168.tsv uses the quartic square argument of v3.169. The eleven rows in (42) use a conic pencil and an obstruction at the sole remaining parameter. All 2,016 choices in the 196 profiles admit at most one completion with labels, profile and source coordinates fixed.
- Section 5, pp. 24–25. The general existence test uses at most four affine unknowns per system. The trace gives recovery over the record field even for a nonreduced algebra. The paper specifies this finite algorithm. The bundled rational example exercises the earlier specialized routine.
- Section 6, pp. 26–38. At real multiplicity two the disjoint profile has both normalized input dimensions at most one. The modular computation concerns the projective line (71). The proof of the global bound includes the boundary orders, possible common roots and the passage to characteristic zero.
- Section 7, pp. 39–40. The adjacent profile retains the earlier bound three. Real multiplicities two, four and six at d = 18 remain open. The allocation counts in (73) are unchanged.

## Data

All eleven files in data/ and the five earlier tables choices165.tsv, choices166.tsv, choices167.tsv, choices169.tsv and lifts168.tsv are byte-identical to the v3.169 distribution (ZIP SHA-256 e4098f805842893a4c0790fd5bbd2878ae105688b369f4e057f3b67a64f695eb). The earlier published theorems and historical filters are inputs. Replay checks the indicated finite computations and symbolic identities. The general arguments are given in the paper.

Preserve leading zeros in every profile. The split order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. In results/choices170.tsv, row168 is one-based in lifts168.tsv with the header excluded. A dash means that the choice was already settled before this 18-row table. The bounds change from two to one on rows 1, 2, 3, 4, 6, 7, 8, 9, 11, 13, 14 and 15. Of the 2,016 entries, the 14 profiles of minimum candidate multiplicity account for 392. These numbers count choices of observed splits before quotienting by stabilizers.

In results/charts170.tsv the five digits in positive are the singleton degrees with positive sign. The next three fields give the labels whose positive roots go to zero, one and infinity. The last field is M in Section 3. The normalized realizations form a subset of the isolated solutions used in the bound.

## Six rational records

The function recover in `code/recover168.py` implements Section 4 of v3.168 over the rational numbers. Run Python with the -B option from the extraction root with the code directory on the import path. Supply a profile string from lifts168.tsv and a dictionary indexed by the six observed splits. Each record is a tuple of three exact integers or SymPy rational numbers in ascending powers of t. Choose a chart where no record has a root at infinity. The output is a list of tuples of five polynomials in t, to be homogenized to degree nine. The entry at the last label outside u is set to zero.

The following control has a repeated root at split 13. Its primitive sextic has a squarefree fiber D7 with no rational root. The determinant (39) of v3.168 vanishes identically, so the correct output is an empty list.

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
python -B code/replay.py --full --archive ../GST_v3.170_distribution.zip
~~~

No network access or earlier distribution is required. Keep other files outside the extraction. The manifest covers the other 51 files. Replay checks the manifest, optionally compares all 52 files to the ZIP, then runs the thirteen checks sequentially and compares their outputs with the logs in `results/`.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| contact170.py | Check degree and incidence identities, the contact bracket, the residue sum and rank and trace examples. |
| degree169.py | Reproduce the inherited integer enumeration, including the earlier dimension estimates before Theorem 1. |
| charts170.py | Enumerate sign vectors and frames and compute the seventeen bounds in Section 3. |
| fiber167.py | Verify the older 2,016-entry table and incidences. |
| lifts168.py | Reconstruct the 18 configurations and height planes. |
| recover168.py | Check the rational input above and auxiliary controls. |
| exchange169.py | Recheck the preceding six exclusions and the unit ideal used in row 4. |
| choices169.py | Verify the previous 2,004 bounds of one. |
| six170.py | Verify the plane configurations, pencil identities, exchange determinants, gcds and lower lift. |
| choices170.py | Regenerate all choices, check the 12 changes and the 392 minimum choices. |
| planes170.py | Verify the local identities, boundary tests and two degree-3080 restrictions over the field of order 10009. |
| counts.py | Recover (73) and the restricted counts. |
| documents.py | Compare source displays, metadata, inherited data, tables and the distribution PDF. |

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.170_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.170_EN.pdf ../B/GST_v3.170_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 40 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `23916f76d1c336e3325e522da9a6b9e44724a7c9e8fda2529a0e43e6d956f910` |
| Distributed PDF, including provenance metadata | `1fe60595337295d36d8e0420694b9df499788fd425afaeda920e9a46343ebbb4` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
