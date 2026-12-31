# Generative Structural Theory v3.83

**A Strict Seven-Thirds Bound for Five Binary Forms**

Preprint · 19 December 2026 · Koji Okino · SD Lab LLC  
ORCID 0009-0003-9273-9813 · DOI 10.5281/zenodo.25327168

## Result and scope

Let five distinct real homogeneous binary forms have common degree n > 0, with one form zero and gcd one. The degree of the gcd of their ten triple Vandermonde products is at most floor((7n − 1)/3). The proof includes rational forms and permits repeated roots.

The difference n/9 + 2 compares two bounds on the same numerator under the equality hypothesis. It does not estimate the gap between 7n/3 and the actual degree of the gcd. Sharpness of the integer bound, a uniform decrease in the coefficient 7/3 and an analogous result for unrestricted integer configurations remain open here.

## Reading the proof

| Pages | Argument |
|---|---|
| 1–3 | The centered quartic and the ten differences force exact split orders at equality. |
| 4–5 | A common translation separates the singleton poles. A quartic interpolation coefficient vanishes, giving a cubic and two residue formulas. |
| 6 | The first pole count bounds each numerator degree. The optional parity argument excludes degree 36. |
| 7 | A second cubic has zero constant term. The outside difference has order r − 1 at a pair root of multiplicity r. |
| 8–9 | A logarithmic derivative forces more numerator zeros than the degree permits. |
| 10 | Five formal examples, the scope of the checks and four references. |

The paper derives all the ingredients it uses. The centered quartic is from v3.69, the parity argument from v3.70, the separated-pair residue count from v3.81 and the affine change from Lemma 3 of v3.82. The result at degree thirty is independent of the nonexistence argument in v3.82.

## Files

- `GST_v3.83_EN.pdf` is the English preprint. Its bytes match the standalone PDF.
- `paper.tex` contains the manuscript and both diagrams. `PROOF_ja.md` contains the Japanese proof with the same 30 numbered displays.
- `ZENODO.md` gives the deposit fields. `REVIEW.md` is a checklist for the argument and accompanying files.
- `code/` holds four checks and three verification and build utilities. `results/` holds the four standard outputs, two build logs, the PDF comparison record and the replay log.
- `SHA256SUMS.txt` covers the other 21 files. The replay log can be reproduced from the distributed files alone.

## Reproduction

Extract the ZIP and work in the extracted directory on Linux or WSL. Keep the ZIP and standalone PDF one directory above it for the comparison below. The programs run sequentially and limit the process address space to 27,500,000,000 bytes or any lower existing limit. Leave Python assertions enabled.

For a quick integrity check and a replay of the calculations, run

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/verify83.py
```

To include the ZIP, standalone PDF and two fresh builds, run

```sh
python3 -B code/verify83.py --archive ../GST_v3.83_distribution.zip \
    --standalone ../GST_v3.83_EN.pdf --rebuild
```

Each option works separately. The archive check compares the complete inventory, CRCs and extracted bytes. The standalone check compares the two distributed PDFs. Rebuilding uses two clean temporary directories with two pdfLaTeX passes in each.

The recorded environment used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6, MuPDF 1.26.11 and pdfTeX 1.40.26 (TeX Live 2025/dev, Debian). The replay log includes the observed Python and library versions. Exact replay compares these fields as well as the outputs. For an individual algebra check with another environment, run `python3 -B code/degrees83.py`, `python3 -B code/local83.py` or `python3 -B code/transform83.py`.

The build uses the packages in the preamble of `paper.tex`, including mathpazo, helvet, microtype, TikZ and bookmark. The recorded builds used a locally generated pdflatex format and a Type 1 font map for the standard fonts, AMS symbols and Pazo. Shell escape is disabled, which accounts for the epstopdf warning. Changes in TeX, fonts or renderers can change digests.

## What is checked

- `degrees83.py` checks the stationary values, quartic cancellation, divided differences, residue algebra, incidence matrix, parity profile and final degree comparison.
- `local83.py` checks six polynomial models at pair roots of multiplicity one through six. For the estimate in (23) it uses a four-node cubic. The fifth derivative need not fit that cubic. These local models test the pole bound.
- `transform83.py` checks the chain rule, elimination of V, logarithmic derivative, regular remainder and orders at infinity. The 31 Laurent models cover singleton orders one through eight.
- `doc83.py` compares the 30 numbered formulas, references, deposit fields, PDF metadata, links, bookmarks, running heads and embedded fonts. It checks link targets as strings.
- `verify83.py` repeats the checks, compares the five table rows in both languages with their degree formulas and checks the positivity step after (18). The complete release can be checked without any preliminary archive.

The passage from local pole bounds to global identities and the nonexistence of equality in arbitrary degree are proved in the manuscript. The sample calculations test intermediate steps.

## PDF provenance

| Copy | Bytes | SHA-256 |
|---|---:|---|
| Standalone and enclosed PDF | 213175 | 5449992326f580a0b669646307050f4d9d07d0f2099a7547f6d035d247331d4e |
| TeX builds A and B | 173676 | e2e9131ae0ebda49f26ab72e98b864d481e89c803fae94bfc1dd0cbf0afe489f |

Storage changed the binary representation of the standalone PDF. The archive contains the copy retrieved from storage. Both clean builds agree byte for byte. The extracted text and RGB pixels at 100 dpi agree with the distributed PDF on all ten pages. Per-page hashes and the source and build log hashes are recorded in `results/pdf_check.json`.
