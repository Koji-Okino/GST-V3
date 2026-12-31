# GST v3.133 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560155

The English paper GST_v3.133_EN.pdf has 24 pages, five sections, three theorems, one lemma, 64 numbered displays and six references. The archive contains the source paper.tex, the Japanese proof PROOF_ja.md and the bibliographic record ZENODO.md. REVIEW.md identifies the steps to check and the dependencies on earlier work.

The quadratic F with smaller block {1,2} must have nonreal roots. In the case of a single double root, 52 necessary signed orders remain in at most 46 reflection classes. On the constant branch of complex scale fibers of length three, the bounds on endpoint directions are 606, two and one when fixing no ratios, (t,w) and (t,w,R), respectively. Both real realizability and existence on this branch remain open.

## Reproduction

Extract to an empty directory. Keep the ZIP, the cited distributions and any fresh builds outside it. Work from the extracted root with assertions enabled. The -B option prevents bytecode caches.

~~~sh
python3 -B code/manifest.py ../GST_v3.133_distribution.zip
python3 -B code/replay.py --full
python3 -B code/rebuild.py ../build133
python3 -B code/pdf_check.py ../build133
~~~

The manifest covers 45 files. The optional argument checks all 46 ZIP members byte for byte. The replay driver compares each program's standard output with its results/NAME.log allowing LF or CRLF line endings. All numerical verification uses exact arithmetic. No optimization solver is needed.

| Replay group | Programs | Tasks |
| --- | --- | --- |
| Default or --standard | 7 | Five mathematical checks, documents and PDF |
| --supplement | 3 | A second chart calculation, two finite fields and the rational boundary algebra |
| --full | 10 | Both groups |

| File in code/ | Displays | Method |
| --- | --- | --- |
| bilinear133.py | (2)–(14) | Sparse integer identities in reciprocal charts |
| orders133.py | (2), (14)–(16) | Odd words, symmetries, printed certificate rows, survivors and pairs |
| rank133.py | (17)–(36) | Octics, maximal minors, integer resultants, gcd and three exceptional tests |
| check133.py | (38)–(45) | Moving quartic, tangent plane and second derivative |
| boundary133.py | (46)–(55), (57)–(60) | Lifted equations, quadratic fields, Jacobian determinants and reflection |
| documents.py | (1)–(64) | Bilingual alignment, metadata and optional source comparisons |
| pdf_check.py | All pages | Archived logs, text, links, renderer and image digests |
| second133.py | (2)–(14) | Cyclic gaps, projective lifts and dense integer matrices |
| modular133.py | (17)–(37) | Cross products, Laplace expansion and direct resultants at two primes |
| quotient133.py | (49), (56) | Multiplication matrices in a rational algebra of dimension 70 |

## Further checks in audit/

The following four optional scripts supplement the ten checks in code/replay.py. Run each from the extracted root. Each script checks its own assertions. Compare standard output with the file of the same name ending in .log in audit/. The last script is the slowest because it computes both integer projections twice.

~~~sh
python3 -B audit/rows133.py
python3 -B audit/pairs133.py
python3 -B audit/local133.py
python3 -B audit/newton133.py
~~~

| Script | What it checks |
| --- | --- |
| rows133.py | Recover the 48 odd orders, count reflection pairs within each candidate list, compare all 11,748 sparse and dense tests, and alter one weight in each certificate in a temporary directory. |
| pairs133.py | Derive the reductions (51)–(54) and table (55) using pairs of rational numbers and polynomial division over each quadratic field. This script uses only the Python standard library. |
| local133.py | Compute quotient dimensions with the additional relations m and m squared. Derive the coefficient in (59) by solving the differentiated equations over the rationals. |
| newton133.py | Reconstruct (28) using Newton interpolation at negative integers. Compare all coefficients with the positive-node calculation and verify exact divisibility by (31) and coprimality of the quotients. |

The two interpolation methods share the symmetric polynomials from rank133.py and the integer resultant routine in FLINT. The negative-node computation checks selected values by explicit Sylvester determinants. It sends progress messages to standard error. The coefficient digests in newton133.log use ascending decimal coefficients separated by single ASCII spaces with no final newline. The equality test compares the polynomials directly.

## Certificate format

The data directory includes orbits119.tsv from v3.119, orders132.json from v3.132 and orders133.json. The two JSON lists consist of triples [seed, word, double]. A record of bilinear133.json has the form [seed, word, double, p, q, weights]. Each [index, multiplier] pair gives a nonzero integer coefficient. The slot indices p and q and all weight indices start at zero.

The list of forms concatenates the strict inequalities, equalities and weak inequalities in construction order, keeping first occurrences within each group. The last group ends with the quadratic tests without forced gaps. In each chart the underlying contrast rows are in lexicographic order. Positions are in the original word. A rotation at the cut changes the reading order and signs. Thirteen certificates use one simple and one double pole. Eight use two simple poles. The verification log gives the nonzero weight count per word.

## Optional comparison with the sources

Place the distribution ZIPs for v3.119, v3.123, v3.130, v3.131 and v3.132 in a separate directory. Their expected names have the form GST_v3.132_distribution.zip. Run the following command with that directory as the argument.

~~~sh
python3 -B code/documents.py ../prior
~~~

This checks those five archive digests, their internal manifests, titles and DOIs, the odd orbit table, the 73 initial words and 15 inherited displays. The earlier theorems are used as inputs. In particular the archive does not recompute the mixed volumes 860 and 98 or the previous local contribution 28.

## Recorded environment

Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11 and pdfTeX 1.40.26 were used. See results/tex_build_A.log and results/tex_build_B.log for the TeX installation. Run checks sequentially. The rank check uses two worker processes for its two integer projections. The address space guard in code/limit.py applies per process when RLIMIT_AS is available. Observe the aggregate ceiling of 27,500,000,000 bytes and any lower host limit.

The TeX builds use two passes, a fixed job name and timestamp, and no shell escape. The two raw PDFs are identical. The distributed PDF has additional metadata and a separate digest. The extracted text and RGB pixels at 100 and 200 dpi agree with both builds on every page using the recorded renderer versions.

For a separate comparison when the TeX installation differs, use the following command. This still requires two identical fresh builds with the recorded text and pixel digests. It reports any difference from the archived raw binary.

~~~sh
python3 -B code/pdf_check.py --visual ../build133
~~~
