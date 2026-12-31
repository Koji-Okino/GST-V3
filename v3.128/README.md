# GST v3.128 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560031

The English preprint `GST_v3.128_EN.pdf` has 16 pages, six sections, four theorems and 42 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for the bibliographic record and `REVIEW.md` for the scope of the checks.

At length three the endpoint triples differ in every corresponding coordinate and both coefficients 1+u² and 1+v² are nonzero. For constant h, the ratios p/x and q/y also differ up to sign. The existence of a complex scale fiber of length three remains open. For the real problem, seven strict inequalities characterize the sign and root-sum test in the individual charts. All six signed orders remain candidates.

## Reproduction

Extract the ZIP into a new directory. Run one command at a time from its root, with Python optimization disabled. Keep all generated files outside that directory. The -B flag suppresses bytecode files.

~~~sh
python3 -B code/manifest.py ../GST_v3.128_distribution.zip
python3 -B code/replay.py
python3 -B code/replay.py --determinants
python3 -B code/rebuild.py ../build128
python3 -B code/pdf_check.py ../build128
~~~

The first command verifies 53 digests and compares all 54 ZIP members with the extracted files. Omit its argument to check the extracted tree alone. The replay compares fresh outputs with the logs in results, allowing LF or CRLF line endings.

| Option for code/replay.py | Programs | Scope |
| --- | ---: | --- |
| No option | 13 | Standard and supplementary checks |
| --standard | 9 | Main computations using stored determinant arrays, controls and documents |
| --supplement | 4 | Second calculations for the six charts, twelve tests, resultants and modular determinants |
| --determinants | 2 | Complete reconstruction of both integer and both Gaussian determinants |
| --full | 15 | All three groups in sequence |

The default replay needs no compiler. The two reconstruction programs use one worker by default. For integer determinants only, --jobs 2 through --jobs 5 are available on systems supporting fork. The Gaussian program uses a C++17 compiler with GCC-compatible options. It invokes c++ or the single executable selected by CXX and builds in a temporary directory. The two replay commands above can be replaced by one run with --full.

The build directory must be new. The last two commands run two clean two-pass pdfLaTeX builds and compare them with the recorded TeX digest. The distributed PDF includes provenance metadata and has a separate digest. All 16 pages are compared with the distribution by extracted text and RGB pixels at 100 and 200 dpi. To allow a changed TeX output digest while retaining those page checks, run the following command.

~~~sh
python3 -B code/pdf_check.py --visual ../build128
~~~

The optional comparison below checks the preceding ZIP digest and all eight files with identical paths and contents.

~~~sh
python3 -B code/documents.py ../GST_v3.127_distribution.zip
~~~

## Calculation guide

| Equations | Programs in code | Check |
| --- | --- | --- |
| (1)–(9) | gaps128.py, controls128.py, strict128.py | Contrast signs, residual sums, two exact projections and seven omission witnesses |
| (10)–(13) | cubics122.py, rows126.py, direction126.py, tests128.py | Cubics, the affine matrix and a reconstruction of the twelve tests before specialization |
| (14)–(22) | pq128.py, pq_full128.py, pq_terminal128.py | Support, degree bounds, integer interpolation and ten rational identities |
| (23)–(30) | isotropic128.py, gaussian128.py, gaussian128.cpp, controls128.py | Endpoint interchange, coefficient reconstruction, norms and eight rank comparisons |
| (19)–(21), (25)–(29) | modular128.py | Additional determinant comparisons at negative nodes in two prime fields |
| (31)–(41) | negative128.py, negative_check128.py | Quotients, minors, exact resultants and two terminal bases by two methods |
| (42) | paper.tex | Consequence of (10) and Theorem 3 |

The two remaining-order files retain the indexing table and six candidates from v3.127. Each entry gives the number of doubled factors, the signed word and the doubled pair. Indices start at zero in the 38-entry table. The files pq0.json and pq1.json store integer coefficients as decimal strings in ascending powers of W. The weights in pq_weights.json apply to both determinants after the twenty columns are omitted. Each isotropic file has two integer lists for the real and imaginary coefficients in ascending powers of v.

## Environment

The recorded runs used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11, GCC 14.2.0 and pdfTeX 1.40.26. Match the renderer versions for the page digests. Typesetting uses the packages listed in paper.tex, including Palatino, Helvetica and Courier fonts.

The calculations ran in the cloud. On systems with RLIMIT_AS, limit.py caps each process at 27,500,000,000 bytes of address space or a lower inherited limit. Use an external job limit to enforce a combined memory ceiling or to limit memory on systems without RLIMIT_AS.
