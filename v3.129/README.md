# GST v3.129 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560048

The English preprint `GST_v3.129_EN.pdf` has 19 pages, six sections, four theorems, one lemma and 50 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for the bibliographic record and `REVIEW.md` for the scope of verification.

For any complex scale fiber of length three, the fourth powers of the two endpoint parameters differ from each other and from one. Both scale quartics have nonzero constant terms. If h is constant, fixing p/x, q/y and v²/u² leaves at most two possible endpoint directions. On the real side, each of the three orders up to reflection gives two necessary conditions linking the two charts.

## Reproduction

Extract the ZIP into a fresh directory. Run these commands from its root with Python optimization disabled. Keep the ZIP and all generated files outside that directory. Use a new build directory. The -B option suppresses bytecode files.

~~~sh
python3 -B code/manifest.py ../GST_v3.129_distribution.zip
python3 -B code/replay.py
python3 -B code/replay.py --determinants
python3 -B code/replay.py --exact
python3 -B code/rebuild.py ../build129
python3 -B code/pdf_check.py ../build129
~~~

The first command checks 49 digests and compares all 50 ZIP members with the extracted files. Omit the ZIP argument to check the extracted files alone. Each replay compares fresh output with the stored logs, allowing LF or CRLF. On Windows the Python executable may be named python.

| Option for code/replay.py | Programs | Scope |
| --- | ---: | --- |
| No option | 14 | Standard and supplementary checks |
| --standard | 11 | Main calculations using the stored determinant arrays, document and PDF checks |
| --supplement | 3 | General tests, 6,632 modular comparisons and ten rational identities |
| --determinants | 1 | Reconstruction of every coefficient by interpolation in prime fields and the Chinese remainder theorem |
| --exact | 1 | Reconstruction of every coefficient by direct integer evaluations and finite differences |
| --full | 16 | All groups in sequence |

Both reconstruction commands check the same two arrays. The default replay needs no compiler. The --determinants program builds its C++17 helper in a temporary directory with c++ or the executable selected by CXX. Direct integer evaluation uses one worker by default. With --exact or --full, --jobs 4 uses four workers for that calculation alone. The three replay commands above can be replaced by one call with --full.

## Calculation guide

| Displays | Programs in code | Checks |
| --- | --- | --- |
| (1)–(13) | cross129.py | Six charts, seven row combinations, six omission witnesses and equal gaps |
| (14)–(22) | identities129.py, construct129.py, connect129.py | Monic division, row degrees, additional rows, constant terms, cubic identities and specialized tests |
| (15)–(19) | general129.py | Second derivation of all twelve tests and reflection signs modulo the endpoint relation |
| (23)–(32) | minus129.py, leading129.py | Nine univariate resultants, four primitive gcds and three terminal bases |
| (33)–(39) | rotation129.py, terminal129.py | Seven vanishing conditions, bounds, sample evaluations, polynomial gcd and ten row identities |
| (37)–(38) | full129.py, full129.cpp, exact129.py, extra129.py | Two full reconstructions and an additional comparison at two primes |
| (39) | quotient129.py | Direct calculation over the rational quotient rings without changing variables |
| (40)–(50) | constant129.py, opposite129.py | Identities, derivative argument, two resultants and the terminal basis |
| Texts and PDF | documents.py, pdf_check.py | Displays, references, metadata, links, build logs, extracted text and rendered pages |

The arrays in data/minor0.json and data/minor1.json are integer coefficients in ascending order starting at the constant term. The variables x,y of rotation129.py stand for X,Y in Section 5.

## Optional reference comparison

The main checks require no additional archives. To check the preceding release and the two files with identical paths and contents, pass its ZIP to documents.py. To verify the archive digests, manifests, titles and DOIs of all five cited versions, pass a directory containing their original distribution ZIPs, named as in the first command.

~~~sh
python3 -B code/documents.py ../GST_v3.128_distribution.zip
python3 -B code/documents.py ../references
~~~

## PDF and environment

Each of two clean builds runs two passes of pdfLaTeX. The build script fixes the job name and time settings. The Library copy has additional provenance metadata and a separate digest. The ZIP contains the same PDF as the standalone Library file. The default comparison with a fresh build requires the recorded TeX output digest and checks the text and RGB pixels at 100 and 200 dpi on every page. To compare the pages even if a different TeX installation changes the binary digest, run

~~~sh
python3 -B code/pdf_check.py --visual ../build129
~~~

The recorded environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11, GCC 14.2.0 and pdfTeX 1.40.26. Match the renderer versions for the page digests. The paper uses Palatino, Helvetica, Courier and the packages listed in paper.tex.

The calculations ran in the cloud. Where RLIMIT_AS is available, limit.py applies a per-process address-space ceiling of 27,500,000,000 bytes or a lower inherited ceiling. A combined memory ceiling requires an external job limit. Use an external limit also on systems without RLIMIT_AS.
