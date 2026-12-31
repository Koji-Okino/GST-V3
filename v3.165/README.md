# Generative Structural Theory v3.165 — Recovery from Six Quadratic Factors for Five Binary Nonics and Degree Bounds in Rank Four

Preprint • Koji Okino • SD Lab LLC • 28 December 2026  
DOI 10.5281/zenodo.25687252

The English preprint is `GST_v3.165_EN.pdf` (32 pages, six sections, six theorems and 70 numbered displays). The source is `paper.tex`. The Japanese proof in `PROOF_ja.md` has the same numbered displays. Deposit information and the direct reference are in `ZENODO.md`.

## Results and scope

- Sections 1–2, pp. 2–13. Among the 964 profiles of v3.164, 196 have at least seven splits of weight at least two. Fix a labelled profile and six quadratic divisors on different such splits, with source coordinates fixed. All 2,016 choices have at most two completions up to translation and scale. For 1,782 choices there is at most one. We have no example requiring two completions. At real multiplicity two, all 392 choices with a known profile and labels give uniqueness conditional on existence. With six matched conjugate pairs and directions but no profile or labels, the upper bound is sixteen up to label permutation.
- Section 3, pp. 14–20. In the normalized coordinates of (23), three prescribed factors give a finite test for the disjoint and adjacent profiles at real multiplicity two. The bounds of twenty and seven are for labelled tuples. The input still varies in five or six real coefficients.
- Section 4, pp. 21–24. The second quartic for the disjoint case has four simple negative roots. The first has no triple root. Equation (40) gives two stronger inequalities.
- Section 5, pp. 25–30. For real forms whose differences span four dimensions the gap 7n − 3d cannot be one. A zero gap requires n divisible by six and at least thirty. At n = 30 the 31 sign assignments meet the integer tests only.
- Section 6, pp. 31–32. Two examples modulo 107 illustrate the reconstruction. No further allocations are removed. Real multiplicities 2, 4 and 6 at gcd degree 18 remain open. The general rank-four bound d ≤ 2n is also open.

| Input from v3.164 | Profiles | Allocations | Orbits |
| --- | ---: | ---: | ---: |
| Real | 961 | 49,644 | 40,352 |
| Real, at least seven factors of degree at least two | 196 | 20,890 | 15,066 |
| Rational | 939 | 49,579 | 40,310 |
| Rational, at least seven factors of degree at least two | 188 | 20,852 | 15,050 |

The eleven files in `data/` are unchanged from the v3.164 distribution (SHA-256 `e4e980d4b8f80b8fd4c09fd95c0904be567cbcefb60598970cce4c8500ec5c90`). Earlier results and filters are inputs. The proofs are in the preprint. The scripts check specified finite cases and polynomial identities. They do not perform an existence search over all source parameters.

## Reading the case list

The tab-separated file `results/choices165.tsv` has one header and 2,016 data rows. Import the profile and split columns as text to retain leading zeros and label lists. Split order is given in (3). Each row lists the profile, number of heavy splits, observed labels, remaining heavy labels, number of light splits, test, residual degree in (16) if applicable, upper bound on the number of completions and membership in the list of fourteen. The last flag is 1 for the 392 choices from that list. Combined with a particular allocation it is still necessary to verify the prescribed real roots.

For a single omitted heavy label, `kernel_possible` means that the necessary incidence tests allow a quadratic covector to kill its vector. The bound is two in this case. The other rows have bound one. No row asserts existence. The enumeration regenerates the entire file and compares its bytes.

## Verification

Extract the ZIP into an empty directory. From its root run

~~~sh
python -B code/replay.py --full
~~~

To compare every extracted file with the archive as well, supply its path, for example

~~~sh
python -B code/replay.py --full --archive ../GST_v3.165_distribution.zip
~~~

No network access or earlier archive is required. Keep other files and build products outside the extraction. The manifest covers the other 33 files. Replay checks the manifest, optionally checks all 34 files against the ZIP, then runs the seven scripts sequentially. It compares the complete output to the logs in `results/`, accepting LF or CRLF line endings in the output.

Use a trusted Python environment with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Versions of dependencies can affect the results of PDF extraction and rendering. Each calculation is subject to an address-space limit of 27,500,000,000 bytes on systems supporting RLIMIT_AS. This is a per-process safeguard. The replay prepends the bundled code directory to the child import path and preserves other nonempty PYTHONPATH entries, resolving relative paths before changing directories. It also sets PYTHONUTF8=1 for its children. To run a single check with PYTHONSAFEPATH enabled, add the absolute path of the code directory to PYTHONPATH for that command.


| Script | Checks |
| --- | --- |
| six165.py | All 196 profiles and 2,016 choices, the three incidence cases in (18) and the 392 choices at real multiplicity two. |
| demo165.py | Recover the seventh quadratic divisor and the tuple for all fourteen omissions in (69) over the field of 107 elements. |
| conic165.py | Label orders, split degrees, node conic, elimination, matrix and reconstruction identities. |
| roots165.py | Quartic identities, collisions, symmetric sums, bounds and equality tests for the disjoint case. |
| gap165.py | Triangle parity, saturation, five conic relations, pair quadrics, integer sign counts and all 64 determinants modulo 13. |
| counts.py | Replay the inherited allocation counts and the coverage in (70). |
| documents.py | Compare 70 displays, numerical tables, case and example outputs, deposit metadata, 11 data hashes and the English PDF. |

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798416000, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.165_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.165_EN.pdf ../B/GST_v3.165_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 32 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A match in that mode establishes agreement only for those comparisons.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `e35e61f316915fd63256680e06789241d11c378a4c92c80971bd03da7d357897` |
| Distributed PDF, including provenance metadata | `ce2bb321eb68992f267abeed0928a20ae1f3bd83d640f643c50c0695eb9e9017` |

Provenance metadata is added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
