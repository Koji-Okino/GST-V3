# GST v3.131 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560112

The English preprint `GST_v3.131_EN.pdf` contains 18 pages, five sections, three theorems, one lemma, 53 numbered displays and three references. The source is paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the bibliographic record. REVIEW.md lists the main proof dependencies and the scope of the checks.

For real forms the last six signed orders with two double roots are excluded. At least eighteen split points are distinct. For length-three complex scale fibers with constant auxiliary polynomial, the direction bounds are 762 with no ratios fixed, six for fixed p/x and q/y, and one if v²/u² is also fixed. Only the middle bound changes here. Existence remains open.

## Reproduction

Extract to a new directory. Keep the ZIP and all new build directories outside this tree. Use Python with assertions enabled. For an isolated environment, install the recorded dependencies with `python3 -m pip install sympy==1.14.0 python-flint==0.9.0 PyMuPDF==1.26.6`. A working pdfLaTeX installation is required only for fresh builds. From the root of the extracted tree run the following commands.

~~~sh
python3 -B code/manifest.py ../GST_v3.131_distribution.zip
python3 -B code/replay.py --full
python3 -B code/rebuild.py ../build131
python3 -B code/pdf_check.py ../build131
~~~

The manifest covers 36 files. With the ZIP argument the program also checks the complete list and the bytes of all 37 archive members. The -B switch prevents new bytecode files. The replay driver runs one check at a time and compares its output with the archived log, allowing LF or CRLF.

| Replay option | Programs | Contents |
| --- | ---: | --- |
| No option or --standard | 7 | Five mathematical checks, documents and PDF |
| --supplement | 4 | Alternative real calculations, structural identities, lexicographic bases and direct elimination |
| --full | 11 | Both groups |

## Program guide

| Displays | Script in code/ | Calculation |
| --- | --- | --- |
| (3)–(13) | in131.py | Contrast quotients, reciprocal coordinate, signs and discriminant |
| (14)–(33) | ln131.py | Intervals, root sums, row identities, derivative, product and square comparisons |
| (34)–(46) | restrictions131.py | Four polynomials, specializations, common factors and removal of the forbidden root |
| (43)–(45), (50)–(52) | octics131.py | Integer interpolation, elimination, factorization and gcds over number fields |
| (46)–(49) | squares131.py | Specialization at minus one and three Gaussian norms |
| Text and metadata | documents.py | Bilingual displays, structure, abstract, DOIs and references |
| English PDF | pdf_check.py | Digest record, links, text, page images and optional fresh builds |
| (7)–(33) | alternative131.py | Direct signs, a linear system in five variables and a second coordinate for the last order |
| (5), (16)–(17), (34)–(43) | structure131.py | Printed table, all seven sums, reversal identities and the value of D at the excluded root |
| (45), (52) | terminal131.py | A second terminal check by lexicographic bases over the rationals |
| (44)–(52) | elimination131.py | Direct resultants, a fraction-free determinant and exact arithmetic in algebraic number fields |

The two ascending coefficient lists in coefficients131.py are checked against the complete resultant computation by octics131.py. They allow the smaller terminal calculation to run separately. No previously computed resultant is needed as input to the main calculation.

The supplementary program `elimination131.py` starts with the four equations and recomputes the data of (44)–(52). Its only local import is `limit.py`. It uses the same arithmetic libraries as the primary programs. Run it on its own with `python3 -B code/elimination131.py`.

## Optional source comparison

Place GST_v3.123_distribution.zip, GST_v3.127_distribution.zip and GST_v3.130_distribution.zip in a separate directory. Run the following command to compare their archive digests, manifests and bibliographic data. These earlier papers are cited for their mathematical results. No earlier ZIP is required by the standard or supplementary checks.

~~~sh
python3 -B code/documents.py ../prior
~~~

## Recorded environment

Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11 and pdfTeX 1.40.26 were used. The TeX engine, package and font details are recorded in results/tex_build_A.log and results/tex_build_B.log. The numerical limit in code/limit.py is 27,500,000,000 bytes per process on platforms with RLIMIT_AS, subject to a lower existing limit. Run sequentially and respect any lower aggregate machine limit.

Both clean builds use two TeX passes, a fixed timestamp, a fixed job name and no shell escape. The distributed PDF includes provenance metadata added after typesetting. Its digest is recorded separately from the raw TeX output. The text and all rendered RGB pixels at 100 and 200 dpi agree on every page with both raw outputs. The PDF checks use the recorded renderer versions.

If the TeX environment differs, the following command permits a visual comparison when the strict binary comparison fails. The two fresh builds must still agree with one another. Report a visual match separately from a binary match.

~~~sh
python3 -B code/pdf_check.py --visual ../build131
~~~
