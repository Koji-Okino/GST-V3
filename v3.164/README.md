# Generative Structural Theory v3.164 — A Quartic Bound and Recovery from Seven Quadratic Factors for Five Binary Forms

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25658295

The English preprint is `GST_v3.164_EN.pdf` (34 pages, seven sections, ten theorems, two corollaries and 78 numbered displays). Its source is `paper.tex`. The Japanese proof in `PROOF_ja.md` uses the same numbered displays. `ZENODO.md` contains the abstract, keywords and two direct references.

## Results and scope

- Sections 1–3, pp. 2–11. A quartic singular at the ten pair directions bounds their total weight by 2n. Its negative pullback divided by the square of the pair product is strictly positive over the real projective line. For the two words 000001222222122 and 000002221221222 at real multiplicity two, the residual root restrictions and the real conic construction are necessary conditions. They do not establish existence or exclusion.
- Section 4, pp. 12–18. For 196 candidate profiles take seven labelled quadratic divisors, one per chosen split, in fixed source coordinates. The 42 by 40 linear map has rank 39 whenever the full profile is realized. Six records cannot give that rank. A second test uses a symmetric matrix and all prescribed factors. With only pairs at total degree 18 it has 28 unknowns.
- Sections 5–6, pp. 19–27. When all observations are known to be pairs, any seven distinct directions determine the coordinate system up to label permutation. For the 14 candidates at two, one may lose any one of the eight records matching a conjugate pair to its direction. Without the pair restriction we give sharp bounds for errors, erasures and whole blocks. Optimal repetition counts are for abstract observations. An alternative explanation need only pass the stated membership test.
- Section 7, pp. 28–34. For real forms with a three-dimensional difference space, the maximum gcd degree is 2n for even n and 2n minus one for odd n. We describe the extremizers, including both possibilities for the singleton at the odd maximum. The general bound 3d at most 7n is weaker in degree nine than the known 18.

| Input from v3.163 | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 49,644 | 40,352 |
| Real, at least seven factors of degree at least two | 196 | 20,890 | 15,066 |
| Rational | 939 | 49,579 | 40,310 |
| Rational, at least seven factors of degree at least two | 188 | 20,852 | 15,050 |

No further allocations are removed here. Existence at total real multiplicities 2, 4 and 6 at gcd degree 18 remains open. The next question for the two words is whether the norm equations (28), the remaining factor constraints and the root tests in Section 2 are compatible.

The eleven tables in `data/` are unchanged from the v3.163 distribution (SHA-256 `50b02adae12c6edb586061efffd93215474311eb631666d26daa213e54ee74fe`). The earlier proofs and the filters encoded in these tables are inputs. The mathematical arguments are in the preprint. The code verifies the enumerations, identities, specializations and numerical counts described below.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.164_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers the other 36 files. Replay checks the manifest, optionally checks all 37 files against the ZIP, then runs the nine scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| quartic164.py | Derivative ranks, sign and endpoint identities, the incidence matrix, 455 triples and 45 planes. Both extremal families and their polynomial identities, with examples of degrees 2–20 and singleton examples of odd degrees 3–21. |
| cover.py | The two label orders, residues, conic, nine minors, polynomial degrees, descent and equilateral normalization. |
| seven.py | Ranks for all 196 profiles, 420 choices and the two skew-line cases in (42). |
| examples.py | Both cubic-field examples from v3.163, positivity of the residual constant, ranks 39 and 27 via exact solutions and prime 107. |
| pairs.py | All six- and seven-pair orbits including both cases without a frame, and all 45 eight-pair sets. |
| robust164.py | All 32,768 supports by cuts and by deletion, the lower-bound sums and integer minimizers for the three residues. |
| weights164.py | Partition costs on 120 cuts for each of 964 profiles, the 961 surviving candidates and 14 minimum candidates. |
| counts.py | The v3.163 allocation replay with checks of the three excluded profiles and the new coverage table (77). |
| documents.py | Matched displays, the five rows and all 120 translates of (53), reference metadata, PDF structure and the eleven table hashes. Optional comparison of external builds. |

The check for (53) compares the source table with the two scripts that use it and with the typeset rows on page 22. It applies all label permutations to each row and verifies the orbit sizes, maximality within the family and the shape of the last row's complement.

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.164_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.164_EN.pdf ../B/GST_v3.164_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 34 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `a8555986a18ec670d3f8949a9c87968bdd4f0e0b6186b38a0c7ce342935d26cf` |
| Distributed PDF, including provenance metadata | `c4bb8c493face07e6cf8686c0ccdef5371ae994c097f51f752e9166fcb68d46b` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
