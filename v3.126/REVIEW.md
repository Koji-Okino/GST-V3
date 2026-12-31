# GST v3.126 · Verification notes

23 December 2026  
DOI 10.5281/zenodo.25530391

## Record 141 and the release

Record 141 covers research draft 01. It reports no findings and four observations. The comparison was part of the drafting process. External peer review remains outstanding. The record is identified below for provenance and is kept separately from the preprint.

| Source | Bytes | SHA-256 |
| --- | ---: | --- |
| Draft ZIP | 276,045 | `db78cf670916865c8245f63ff1eedc3b0b6bbfe1960c839599cca928bbb8eae8` |
| Draft distribution PDF | 251,132 | `1d245888084db399b4a51eb42748f0fcdf8a118248aee5d79d7e8dee56128195` |
| Draft TeX output | 208,983 | `9609dfc6e18591ff36ff5ea1240e72913ec0300ba99eae84400eb6cb06a11b0c` |
| Record 141 | 52,887 | `61b2f0a05568dd1b6fff2cb98a5d2b2396f0cfa3a4a953260c2533ce64aaf73b` |

The record describes a separate construction of the 165 rows, an independent search for integer weights of the same form and a check of the supplied weights. Its symbolic calculations used the same SymPy and FLINT libraries as the distribution. It computed the two main resultants directly and did not reimplement the interpolation. Its pdfTeX 1.40.25 builds matched the draft in text and rendered pixels but differed from the recorded TeX bytes. In the release environment, pdfTeX 1.40.26 reproduced the draft TeX digest above in both clean builds.

## Changes since draft 01

All four theorem conclusions and all 45 numbered displays are unchanged. The two order tables, the integer certificates and the programs for the mathematical calculations are byte-identical to those of the draft. The title, six keywords and three references are unchanged. The abstract and the matching description in ZENODO.md now state the length-three hypothesis explicitly for the constant case.

- Sections 1 and 2 define visibility in terms of the block sum and give the two divisibility arguments in (12) separately. The double pole in (8) varies between the last two rows. A reflection-invariant order gives no fixed-point assumption on the realization.
- Section 3 identifies the source of the nonzero factors in (25), specifies the two monic divisors in (28) and explains the determinant argument in the fiber algebra.
- Sections 4 and 5 distinguish reused symbols and specify the return to the original compressed equations for the seven Gröbner basis tests. The Japanese heading for Section 5 uses the equation for opposite parameters directly.
- The only Python files changed are documents.py, rebuild.py and pdf_check.py. The latter two follow the release filename and header. The language checks in documents.py use Unicode escapes. The new comparison of (3) with the certificate targets also rejects each of the sixteen individual sign reversals. Fourteen signs concern certificate targets and two compare directly with zero.

## Scope and dependencies

The final v3.125 ZIP used as input has SHA-256
876bf09e1418eb370c2654c2b4dbf5a5363b24d851013d9a217ca2ac7cc7851e.

The optional provenance test compares three complete programs (cubics122.py, limit.py and manifest.py), two JSON tables, and the functions scale_rows and reflection. The preceding split profile, sign rule, endpoint model, length bound and earlier exclusions enter as cited results. The 101,008 leaves from v3.125 enter through its published result. The present archive does not repeat the leaf calculations. The candidate table did not change. The four orbits still have sizes 2, 2, 2 and 1.

The paper distinguishes the coordinate at a double pole in Section 1, actual monic endpoints in Section 2 and projective representatives in Sections 3–6. The reflection of an order need not fix a realization. The bounds on distances use G, K, M at 0, 1 and infinity. No conclusion of realizability follows from a strict inequality.

## Exact calculations

The paper proves the sign and positivity arguments. Integer linear certificates check (3), including the signs of all strict multipliers. The symbolic checks of the intermediate formulas and of the rational identities in Section 2 supplement those arguments. Formal verification in a proof assistant remains outside the scope of this work.

The scale argument takes place in the quotient by a monic cubic. It works with multiplicities and a possibly zero determinant H. Each resultant is used in the common-root direction. The three temporarily removed quadratics are included in the seven terminal checks. Products tested for zero remainder are products of quantities forced to be nonzero. A zero of a resultant can be extraneous, including when a leading coefficient vanishes.

Integer interpolation in the main chart uses 1,539 and 1,658 nodes and two extra check values for each polynomial. A second method uses the multivariate resultant operation. The outputs agree in all 1,518 and 1,641 coefficients respectively. Both methods start from the same three determinants and use FLINT arithmetic. This is a method comparison with shared inputs. The two modular examples of cubics122.py are regression tests only. The new eliminations use exact integer or rational calculations.

## Development history

- A working note initially omitted the term +M in the last identity of (8). Subtracting the sums for rows 2 and 65 gives A+B+M-2N-r65. The corrected formula is in both texts. The certificates already used the full sums. All intermediate identities were then checked by integer combinations.
- An auxiliary check of the slope of b-ka initially extracted a coefficient before expanding the product. It failed its assertion. Expanding the polynomial first fixed the check. The elimination inputs and results were unchanged.
- Exploratory reductions with more equations or different determinants did not provide proofs for the general constant case or for excluding any of the seven orders. No failed search is used to establish an exclusion.
- A draft section heading with math shifts generated a PDF bookmark warning. It was reworded before the clean builds. The distributed PDF has a different binary representation from the TeX output. Both clean outputs are identical, and both match the distributed file in extracted text and RGB pixels on all 15 pages at both resolutions. The digests are in results/pdf_check.json.
- The isolated negative tests cover order, letter sign, four types of certificate changes, mixed parity and a zero determinant. Eight altered inputs are rejected. The restored inputs pass. The checks do not constitute an exhaustive test of the software.

## Release checks

The release uses the titles and DOIs of v3.125, v3.123 and v3.120 from the archived sources. The eleven replay logs include the updated document checks. The two data tables and ten of the eleven replay logs agree byte for byte with draft 01.

During setup the initial TeX invocation lacked a local pdflatex format. A first font map configuration also named two missing maps. Building the format and using the installed Pazo and AMS font maps in the workspace restored the original draft build. A duplicated block in an intermediate version of the table check was removed before release. Its output was unchanged. An initial staging check counted the manifest before it was created. The package builder now reserves the manifest entry before counting and fills it with the digests of the other 40 files.

The English header now reads PREPRINT on all fifteen pages. Excluding that header, pages 4, 6, 7, 8, 14 and 15 have identical text and RGB pixels to the draft at both resolutions. The new TeX output and distributed PDF have the following digests. Both builds match the distributed PDF in extracted text and RGB pixels at 100 and 200 dpi. The archive includes the distributed PDF.

| Output | Bytes | SHA-256 |
| --- | ---: | --- |
| TeX output, builds A and B | 210,194 | `bd2b10868d8d9e328a926c31c85ad657888cd99400b062a19db9d38fe7f67513` |
| Distributed English PDF | 252,633 | `1703b4256e1fd649a5219543bb7743b635916c5d5f4d765cb0fb75ed74e57e1e` |

## Open questions

All seven signed orders for two simultaneous double roots remain candidates. The lower bound is seventeen distinct split points. It remains open whether a real realization exists or whether any complex scale fiber has length three. At that length, the general constant case remains open, as does the case of opposite parameters with both other endpoint coordinates different.
