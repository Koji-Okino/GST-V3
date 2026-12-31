# Generative Structural Theory v3.169 — Hermite Interpolation for Five Binary Forms and the Exclusion of Degrees 26 and 29 at Gap Two

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25687367

The English paper is GST_v3.169_EN.pdf (32 pages, six sections, five theorems, 84 numbered displays). Its source is paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit fields and four direct references.

## Scope

- Section 1, pp. 2–5. With the signed singleton divisors fixed, three pair functions determine the projective tuple. Complementary pairs have opposite higher coefficients in (7). Formula (10) counts additional evaluations.
- Section 2, pp. 6–9. A partial degree specification is impossible. Equations (14)–(20) construct the two integer resultants in each of fourteen cases. The exact gcds in (22) exclude common roots away from (19).
- Section 3, pp. 10–16. Theorem 2 excludes both degree-26 patterns and row III in degree 29. For row IV in degree 29 the matrix in (41) has full column rank modulo 10007. Its 163,932 columns include the monomial z^34. All denominators are units at this prime. A characteristic-zero solution would give a nonzero kernel vector with z = 1. Thus 7n − 3d = 2 requires n ≥ 32 in real rank four. The three remaining integer patterns in degree 32 have dimension bounds 6, 4 and 6 in graph order I, III and IV. Existence remains open.
- Section 4, pp. 17–23. Six additional choices have at most one geometric completion with labels, profile and source coordinates fixed. There are 2,004 such choices among 2,016. In 184 of 196 profiles every choice has this bound. The other twelve choices have at most two completions each. No example with two completions is known here.
- Section 5, pp. 24–30. For the disjoint profile at total real multiplicity two, the middle point lies strictly between the two middle roots. At fixed b, c, h the procedure tests at most 64 labelled candidates, or 16 after the two internal exchanges. These parameters differ from the three fixed monic factors in v3.168. The earlier bounds with those factors fixed still apply.
- Section 6, pp. 31–32. No allocation is eliminated. The two priority profiles retain normalized input dimension bounds two and three, respectively. The general gap-two problem and real multiplicities two, four and six for nonics at d = 18 remain open.

## Data and exact computation

The eleven files under data/, the three tables choices165.tsv through choices167.tsv and lifts168.tsv under results/ are byte-identical to those in the v3.168 distribution (ZIP SHA-256 0fb2f02b2f50db1b1c90b972632077dad0607b701b2313706b474ba29be2d2ea). Earlier theorems and historical allocation filters are inputs. The scripts check specified identities and finite calculations. The general arguments are given in the paper.

Preserve leading zeros in all profile strings. The split order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. The 18 data rows of lifts168.tsv are numbered from one, excluding the header. The new choices169.tsv records the same 2,016 profile and observation pairs in the order of choices167.tsv. Its last four fields give the old bound, the row of lifts168.tsv when applicable, the argument in Section 4 or its status, and the new bound. The six changed rows have numbers 5, 10, 12, 16, 17 and 18 in lifts168.tsv. The other twelve are listed in (84).

The restricted rows of (83) have at least seven split factors of degree at least two. The 14 minimum profiles account for 392 choices, all with bound one. At total real multiplicities two, four and six the inherited real counts are 14, 177 and 1,189 allocations in 14, 142 and 900 orbits. These necessary conditions do not imply realizability.

The rank computation uses the restriction recurrence (42). It never allocates the entire matrix. All elimination is over the prime field, with integer representatives. The default uses exact integer-valued products in binary64 within the proven bound. For a second run with signed integer storage throughout use the command below. It can be considerably slower. The expected output is results/iv169.log in both modes.

~~~sh
python -B code/iv169.py --int64
~~~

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
python -B code/replay.py --full --archive ../GST_v3.169_distribution.zip
~~~

No network access or earlier distribution is required. Keep other files outside the extraction. The manifest covers the other 47 files. Replay checks the manifest, optionally compares all 48 files to the ZIP, then runs the twelve checks sequentially and compares their outputs with the logs in `results/`.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| degree169.py | Recount (27)–(28), verify the three relabellings and compute the bounds in (29). |
| hermite169.py | Verify (7)–(8) and recompute the fourteen characteristic-zero eliminations of (22). |
| identities169.py | Check inversion, the numerator in (33), the two differential equations and the fifteen pivots. |
| iv169.py | Generate the eight equations, impose restrictions and compute all nullities through weight 34. |
| fiber167.py | Reconstruct the 2,016 old choices using inherited bounds and check the incidences. |
| lifts168.py | Reconstruct the 18 configurations and height planes. |
| recover168.py | Run the inherited rejection example and the auxiliary extension and infinity controls. |
| exchange169.py | Recompute the six configurations, the trace conditions and the unit ideal for rows 10 and 12. |
| choices169.py | Check the updated table by exact profile and observations. |
| planes169.py | Verify the plane values, the subtraction in (70), recovery of all four entries, the collision calculation, the three resultants and the 19 coefficient signs. |
| counts.py | Recover (83) from inherited data and match all 2,016 choices including the 392 minimum choices. |
| documents.py | Check both texts, metadata, tables, source hashes and PDF. |

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.169_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.169_EN.pdf ../B/GST_v3.169_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 32 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `52af4e63ce5ffae2972faec0a5f3a4dff93d5e94f046deb22175b79ce5e31e4b` |
| Distributed PDF, including provenance metadata | `1f4320fc3425bb900f2087ce428faa09e32e90bfbece89f8b667f6e44f673315` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
