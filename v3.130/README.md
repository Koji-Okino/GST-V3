# GST v3.130 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560087

The English preprint `GST_v3.130_EN.pdf` has 23 pages, six sections, four theorems, three lemmas, 64 numbered displays and four references. The source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for the bibliographic record and `REVIEW.md` for the scope of the computations.

At length three with constant h, the upper bounds on complex endpoint directions are 762 without a prescribed ratio, seven for fixed p/x and q/y, and one if v²/u² is fixed as well. Whether such a fiber exists remains open. On the real side all three remaining orders up to reflection exclude a neighborhood of equal spacing.

## Reproduction

Extract the archive into a fresh directory. Keep the ZIP and new build directories outside the extracted tree. From its root run the following commands with Python optimization disabled. The -B option suppresses bytecode files.

~~~sh
python3 -B code/manifest.py ../GST_v3.130_distribution.zip
python3 -B code/replay.py --full
python3 -B code/rebuild.py ../build130
python3 -B code/pdf_check.py ../build130
~~~

The first command checks 41 digests and compares all 42 members with the ZIP. With no argument it checks the extracted tree alone. Each replay compares the output of the selected programs with the archived logs, allowing LF or CRLF. The checks reconstruct the elimination polynomials and volumes directly.

| Option for code/replay.py | Programs | Scope |
| --- | ---: | --- |
| No option or --standard | 9 | Main calculations, documents and PDF |
| --omissions | 1 | Omission of individual facet normals |
| --supplement | 4 | Interval enclosure, second elimination, three extra specializations and face counts |
| --full | 14 | All three groups |

## Guide to the calculations

| Displays | Program in code/ | Scope |
| --- | --- | --- |
| (1)–(18) | gaps130.py | Signs, sum identities, invisible factors, product ratios and examples |
| (19)–(32) | affine130.py | Four exclusions, eight integer resultants and four rank certificates modulo 1,000,003 |
| (33)–(42) | rank130.py | Reflection, divided minors, exact resultants and terminal basis |
| (43)–(48) | ratios130.py | Octics, product exclusion and row rank |
| (49)–(52) | projection130.py | Bivariate resultant, exact division, specialization at 7 and exceptional curve |
| (53)–(61) | lift130.py | Four quadratics, local equations and allowed changes of coefficients |
| (58)–(64) | volume130.py | Supports, 46 sums, face lists and normalized volumes |
| Documents | documents.py | Bilingual displays, headings, abstract, metadata and references |
| English PDF | pdf_check.py | Metadata, links, text and RGB digests, build logs |
| (62)–(64) | omission130.py | Reversed lists and 167 single omissions in the two full sums |
| (6)–(17) | box130.py | Rational interval bounds for five independently varying gaps |
| (21)–(32) | rescheck130.py | Second integer construction through (30) and direct resultants modulo 65,537 |
| (49)–(52) | sections130.py | Integer determinants and forward differences at t = −3, 11, 17 |
| (64) | faces130.py | Integer half-space intersections and exact ranks of vertex sets |

## Optional comparison with the earlier preprints

If the three cited GST distribution ZIPs are available, put them in a separate directory using their original names, such as `GST_v3.129_distribution.zip`. The following command checks their digests, manifests, titles and DOIs. Passing the path of the v3.129 ZIP alone checks that version only. Reference [4] is identified in the paper and is outside the archive check.

~~~sh
python3 -B code/documents.py ../prior
~~~

## Environment and PDF identity

The recorded versions were Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11 and pdfTeX 1.40.26. Python with these three packages suffices for the replay. The separate rebuild uses pdfLaTeX with the packages in paper.tex and the Palatino, Helvetica and Courier fonts.

Each clean build runs two passes under fixed time and job settings. The standalone PDF and the PDF inside the ZIP are byte-identical. The distributed PDF includes additional provenance metadata. Its digest and the raw TeX digest are recorded separately in `results/pdf_check.json`. The default comparison with fresh builds requires the recorded TeX digest and compares the rendered pages to the distributed PDF. For a different TeX installation, the following command allows a different binary digest while still checking the extracted text and the RGB pixels at 100 and 200 dpi on every page.

~~~sh
python3 -B code/pdf_check.py --visual ../build130
~~~

Use the recorded renderer versions for the page digests. Calculations were run in the cloud. Where RLIMIT_AS is available, limit.py enforces an address-space ceiling per process of 27,500,000,000 bytes or a lower existing limit. Use an external job limit for a combined ceiling or on systems without RLIMIT_AS.
