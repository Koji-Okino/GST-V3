# Generative Structural Theory v3.150

**A Sextic Square Test, Scale Fibers and Birational Projections for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626481

The English paper `GST_v3.150_EN.pdf` has 31 pages, four theorems and one proposition. The source is `paper.tex`. All 68 numbered displays appear in the same order in the Japanese proof `PROOF_ja.md`. Deposit metadata and seven direct references are in `ZENODO.md`.

## Results and scope

1. In the real equality problem without real projective roots, a three-parameter construction and a binary sextic square test characterize existence. The four rational examples pass the preliminary tests and fail the square test. None realizes equality.
2. In the separate normalized complex scheme, an endpoint of minus one forces scale length at most one. Together with v3.149 the same holds for either sign of one. No reducedness assumption is used.
3. In the real equality problem allowing real roots, a double cover at a pair center needs all ten projected marks. The tangent at the common point of the three four-point lines must have contact exactly three.
4. Every supported singleton projection is birational. At least 10,933 of the 10,940 projections must be birational if their profiles are realized. Seven centers in six profiles remain open. All 964 profiles remain candidates.

The questions of attainment of degree 18, existence of the all-even profile and occurrence of length two in general remain open.

## Verification

Extract into a clean directory. Use the Python executable for the environment below, with assertions enabled. No network connection or prior archive is needed for the full replay.

```sh
python -B code/manifest.py ../GST_v3.150_distribution.zip
python -B code/replay.py --full
```

If `PYTHONSAFEPATH` is set, Python may omit the script directory from its import path. For a trusted extraction, add that directory for the current command. For example, in a POSIX shell use

```sh
PYTHONPATH="$PWD/code" python -B code/manifest.py ../GST_v3.150_distribution.zip
PYTHONPATH="$PWD/code" python -B code/replay.py --full
```

Use the same prefix for the optional checks if needed. Avoid isolated mode (`-I`), which ignores `PYTHONPATH`.

The manifest command checks the extracted files and compares them with the ZIP if the path is supplied. It checks for extra files, including bytecode caches. Run it before creating other files in the directory. Each replay check writes to standard output, compared in full to the corresponding log in `results/`. Two child processes can run concurrently. Use `--serial` for one at a time. The guard in `code/limit.py` caps each process at 27,500,000,000 bytes where RLIMIT_AS is available. It does not enforce an aggregate cap across processes.

Tested with Python 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Renderer changes may alter pixel digests. Unicode text files use UTF-8. A single check can be run directly, for example `python -B code/scale150.py`.

### Standard checks

| Script | Calculation |
| --- | --- |
| even150.py | Both roots of the ratio equation, interpolation, polynomial identities, label counts and rational examples |
| scale150.py | Exceptional parameters, five factors, eight direct resultants, infinity bound, finite quotient ranks, modular gcds at two primes and 17 endpoint field tests |
| pair150.py | Classification of eight and nine marks, parametrizations, interpolation and all 51 exclusions |
| ten150.py | Exclusion of contact four using trace, norm, two eliminations and a real inequality |
| singleton150.py | Enumeration, conic slots, divided differences, invertible pivots and two selections of resultants for (61) |
| fields150.py | Gcd calculations in characteristic zero, primitive elements, lexicographic Gröbner bases and the seven rank obstructions |
| family150.py | Signed cofactors, norm at infinity and four gradient minors, including the identically zero one |
| count150.py | Input and output records, open centers, reflections and profile counts |
| documents.py | Metadata, references, page guide and all numbered displays |
| pdf_check.py | Source, build logs, distributed PDF, link set, command, section pages, text and pixels |

The default replay runs these ten checks. The option `--supplement` runs the three checks below. The option `--full` runs all thirteen.

| Script | Additional check |
| --- | --- |
| recount150.py | Reconstruct the 361 predecessor records from the profiles by matching copies. Apply earlier exclusions as stated theorems and recover the 173 inputs. |
| residue150.py | Verify the 24 factor occurrences using specializations at 1009 and 1013 with both the derivative gcd including infinity and the direct gradient rank. |
| geometry150.py | Check the grid coordinate changes, conic slots and the trace and norm formulas for contact three. |

The field and residue checks share the same equations. Only their last stages use different arithmetic. The degree 4,666 for the first large resultant is a modular value. The bound for the other resultant is proved over the rationals before comparison at 1,000,003. The calculation at 998,244,353 repeats the modular check. Computation checks the indicated identities, ranks and finite enumerations. The geometric reductions and the dependence on earlier work are described in the paper.

### Reproducing the intermediate counts

The degrees in (30) and the residual factors after (47) refer to the selected minors. In (30) the pivot rows form the set of the first 17 rows. In group III of (47) the simple places are processed in the order 0, 1, infinity, a, h, b, r, e. Other row selections can change the gcds.

Equation (61) uses at most the first five ordered equations. Among 102 lists this leaves 83 constant and 19 finite cases. The last two lines of `results/singleton150.log` report a separate comparison. Adding the resultant in u of entries 1 and 8 where available makes the gcd constant for lists 69 and 70 as well. The two field checks retain all 19 original lists and 24 factor occurrences. The lexicographic check uses the same projected equations and compares the reduced bases with the power basis results for both coordinates.

For (63) and (66), the last row vanishes identically. The first eleven coefficient rows extended in turn by rows 11, 12 and 13 (numbered from zero) give determinants of degrees 44, 44 and 43. Their primitive gcd suffices on the whole admissible family, including t = 1/3.

## Data

Read the entries of `data/profiles143.txt` as strings. The five singleton weights are followed by ten pair weights in lexicographic order. Each line of `data/choices149.jsonl` gives one of 361 earlier choices. Of these, 173 have result equal to open. The corresponding lines of `data/choices150.jsonl` retain their order and update the result.

| Field | Meaning |
| --- | --- |
| profile | A 15-character string, including leading zeros |
| center | One or two indices numbered from 1 through 5 |
| reflection | Whether this choice requires the global reflection |
| marks | Entries [q, m, w0, w1, pairs] with coordinate triple q, multiplicity m, two weights and sorted sums of paired heights |
| result | singleton-six, pair-eight, pair-nine or open in the new file |

Count a center once per profile. Filter on `result == "open"` in the new file to recover the seven rows of interest. The two rows for profile 111101221221111 are distinct projections. Only those two require a global reflection. In the singleton calculation, lists are indexed from zero after sorting by the number of equal pairs and then lexicographically. Within a list the axis permutation places the preferred double mark last and preserves the order of ties.

## Optional checks

Place the seven cited distribution archives in a sibling directory named `priors`, keeping names such as `GST_v3.149_distribution.zip`. Run

```sh
python -B code/priors150.py ../priors
```

This checks the archive hashes, 315 internal digests, 334 bilingual displays, 12 inherited files and the cited inputs. The expected output is `results/priors150.log`. This comparison does not reprove all earlier results.

For two fresh two-pass pdfLaTeX builds, choose a new external directory. The reference version is pdfTeX 1.40.26. Use the same fonts and packages for a strict comparison.

```sh
python -B code/rebuild.py ../build150
python -B code/pdf_check.py ../build150
```

The distributed PDF includes additional provenance metadata that is separate from the typeset pages. Compare the two builds byte for byte with each other and with the recorded TeX output. Compare the distributed PDF with them by text and RGB rendering at 100 and 200 dpi on all pages. The original reference hashes and page digests are in `results/pdf_check.json`. With a different TeX environment, `python -B code/pdf_check.py --visual ../build150` permits a mismatch against the recorded TeX binary only after the two fresh builds agree with each other and all text and render checks pass.
