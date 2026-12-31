# GST v3.134 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560176

The English paper GST_v3.134_EN.pdf has 20 pages, five sections, three theorems, 63 numbered displays and five references. The source is paper.tex. PROOF_ja.md contains the Japanese proof with the same displays. ZENODO.md is the bibliographic record. REVIEW.md gives a mathematical review guide.

At least five of the seven quadratic splits have nonreal roots. With a double root there are at most eight distinct real marks and 35 candidate orders in at most 29 reflection classes. On the constant branch at length three, a fixed pair of ratios gives at most one direction. Without fixing ratios there are at most 590. Existence remains open.

## Reproduction

Extract to an empty directory. Keep the ZIP, prior distributions and build directories outside it. From the extracted root, with assertions enabled, run

~~~sh
python3 -B code/manifest.py ../GST_v3.134_distribution.zip
python3 -B code/replay.py --full
python3 -B code/rebuild.py ../build134
python3 -B code/pdf_check.py ../build134
~~~

The manifest covers 43 files. The optional ZIP argument compares all 44 members byte for byte. The replay driver compares standard output with results/NAME.log, treating LF and CRLF as equivalent. The default group has seven checks. Use --supplement for the three additional checks alone. The --full option runs all ten. The verification uses exact arithmetic and needs no optimization solver.

| Program in code/ | Displays | Task |
| --- | --- | --- |
| simple134.py | (2)–(20) | Sparse identities, surviving orders and reflection pairs |
| orders134.py | (2), (17)–(20) | Expansion of 14 orbits to 48 odd orders, profile permutations, tables, changed-weight tests |
| pair134.py | (21)–(39) | Interpolation of two minors, integer projection, degree preservation, four exceptions |
| delta134.py | (40)–(51) | Auxiliary determinant, moving quartic, two kernels, contracted Hessian |
| corner134.py | (54)–(60) | Boundary charts, substitutions, slope and both perturbations |
| documents.py | (1)–(63) | English and Japanese displays, bibliographic record, optional archive checks |
| pdf_check.py | All pages | Text, links, metadata, build logs and rendered images |
| second134.py | (3)–(18) | Dense real-root calculation using projective lifts |
| modular134.py | (27)–(35) | Laplace expansion and two finite-field projections |
| taylor134.py | (46)–(53) | Cleared polynomial jets and the second-order coefficient |

## Three optional checks in audit/

These programs run separately from the ten replay checks. Compare standard output with the corresponding .log file in audit/. Progress messages go to standard error. Run the commands from the extracted root.

~~~sh
python3 -B audit/weights134.py
python3 -B audit/exceptions134.py
python3 -B audit/integer134.py
~~~

| Program | Calculation |
| --- | --- |
| weights134.py | Compare the sparse and dense columns, including the 19 extra squares. Add one to each of the 2,184 used weights in turn. Verify that every change gives the same nonzero polynomial in both bases. |
| exceptions134.py | Check 11 reciprocal identities, divide before reducing modulo each exceptional factor, and use integer resultants to verify coprimality for all four groups in (38). |
| integer134.py | Compute both integer resultants in (33), verify their primitive gcd and compare with two explicit Sylvester determinants at d = −7. |

The last two programs take their symmetric polynomials and interpolation routine from pair134.py. They check additional arithmetic with the same inputs. For each exceptional factor of degree m the two quotient polynomials have degree at most m − 1 in d. The Sylvester matrix has 104 rows, so the interpolation bound is 104(m − 1). Each result is checked again at d = −11.

The longer calculation uses d = 7 through 7791 for U and 7 through 7692 for V. Extra values at 7792 and 7693 check the interpolants. The primitive gcd is G0/(d − 4), of degree 1175. The exact division of V uses all of G0, of degree 1176. The coefficient digests in integer134.log use ascending decimal coefficients in ASCII, each followed by a single LF, including the last one.

## Certificate data

The two orders files in data/ contain triples [seed, word, doubled letter]. The odd orbit table orbits119.tsv and orders133.json are unchanged inputs from v3.119 and v3.133. A certificate in simple134.json is [seed, word, double, pole, squares, weights]. The pole position and weight indices start at zero. Each square is specified by its integer coefficient vector, with the coordinates in the order of Section 2. Each weight is an [index, multiplier] pair.

The indexed list concatenates strict quadratic tests, quadratic equalities and extra squares. The first two groups each retain the first occurrence of every distinct coefficient vector. The visible first and second sums in the program are scaled by the absolute block sum. No division by an unknown leading coefficient occurs at an invisible pole.

## Prior distributions and scope

Place GST_v3.119_distribution.zip, GST_v3.130_distribution.zip, GST_v3.131_distribution.zip and GST_v3.133_distribution.zip together in a separate directory. The optional command

~~~sh
python3 -B code/documents.py ../prior
~~~

checks all four archive digests and their 171 internal digests, titles, DOIs, the two input files, all 48 reconstructed odd orders against their original rows and the bodies of 15 inherited displays. The previous theorems are inputs. The checks use the mixed volumes 860 and 98 and the preceding 156 units of multiplicity without recomputing them.

The command python3 -B code/pair134.py --modular is a shorter diagnostic. The standard run performs the integer computation of the second projection as well. The proof needs that integer computation. The modular check alone does not establish the characteristic-zero result.

## Environment and builds

Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11 and pdfTeX 1.40.26 were used. Run tests sequentially. The integer projection uses four workers on disjoint parts of the grid and can take several minutes. The address-space guard in code/limit.py is per process where RLIMIT_AS is available. Observe the aggregate ceiling of 27,500,000,000 bytes and any lower host limit.

The two clean builds each use two passes with a fixed timestamp, job name and no shell escape. The raw PDFs are identical. Additional metadata in the distributed PDF changes the byte digest. The text and RGB digests at 100 and 200 dpi match on every page. The recorded log digests and both PDF digests appear in results/pdf_check.json.

For a separate visual comparison when the TeX installation differs, use

~~~sh
python3 -B code/pdf_check.py --visual ../build134
~~~

This requires identical fresh builds and the recorded text and image digests. It reports a difference from the archived raw PDF explicitly.
