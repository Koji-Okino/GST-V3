# Generative Structural Theory v3.101

**Infinitesimal Deformations and Fiber Bounds for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25431840

## Scope

The results concern the normalized labelled real model for a putative exception to the twice-degree bound in degree nine. Roots can have multiplicity two. The counts are upper bounds on distinct points. The existence of even one realization, the finiteness of the full set and the bound v ≤ 18 in degree nine remain open.

| Question | Result | Location |
|---|---|---|
| Can the determinant be tested before reconstructing N and O? | A polynomial in five coordinates has 1,521 terms, total degree 22 and degrees (10,9,5,4,6). | (9)–(15) |
| Which sextic rows lift to first order? | A matrix of size 38 by 28 and two ramification counts give the image and kernel. | (16)–(27) |
| How many points can share a tangent value? | At most 30,233,088 for each finite mark and 7,558,272 at infinity. | (28)–(33) |
| What if the entire real set is finite? | At most 219,189,888 labelled points under this hypothesis. | (34) |
| Does a rank-15 point lie on an arc? | Three Taylor residuals through order 22,674,816 decide this in principle. | (35)–(37) |
| How many integer bases can have an infinite fiber? | At most 30,233,088. A particular small working base is still unknown. | (38)–(39) |
| Which input orders are excluded? | Rows 1, 6, 33, 75 form a single orbit. There remain 76 orders in 21 classes. | (40)–(44) |

The row criterion and the lift apply at realizations. Tangent vectors need not integrate. The Taylor test requires an actual solution, rank 15 and a chart containing the three independent quadrics. No solution of the open system is supplied. The constructed examples illustrate individual checks.

## Contents

- `GST_v3.101_EN.pdf` and `paper.tex` contain the 19-page English manuscript.
- `PROOF_ja.md` gives the Japanese proof with the same 44 numbered displays.
- `ZENODO.md` contains the registration text. `REVIEW.md` gives the notation, the excluded words and a 15-item proof checklist.
- `data/` contains the 80 input words, the profile and two new certificates. `results/` contains the six output tables and verification records. `code/` contains the programs.
- `SHA256SUMS.txt` covers every other member by relative path. Extract the ZIP without altering line endings. There is no enclosing folder.

## Reproduction

Run from the extracted directory. The recorded environment used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 with MuPDF 1.26.11 and pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). Use ordinary Python with assertions enabled. The scripts are sequential. Where RLIMIT_AS is available, `limit.py` caps the soft address-space limit at 27,500,000,000 bytes or any lower existing limit. On other platforms use an equivalent external limit. The large Taylor cutoff is checked on a monomial chain by exact substitution. The two typesetting commands require pdfLaTeX with the packages and fonts used in `paper.tex`.

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/run.py
python3 -B code/triangle.py --export ../gst101-tables
python3 -B code/documents.py
python3 -B code/pdf_check.py
python3 -B code/rebuild.py ../gst101-typeset
python3 -B code/pdf_check.py ../gst101-typeset
```

The two output directory names must be unused. The first command checks the manifest for the other 44 files in this 45-file archive. On systems without GNU coreutils, use the relative paths in the manifest with a SHA-256 utility. The mathematical replay compares eight standard outputs line by line and all six tables byte for byte. The export is an additional copy. Printouts from the two certificate verifiers can also be obtained by running `code/residual.py` and `code/second.py` separately.

| Program | What it checks |
|---|---|
| `criterion.py` | Integer expansion in the reconstruction coordinates, row scaling, exact division by b−a and the three leading coefficients. |
| `congruences.py` | The four saturated products, finite split identities and the indicator at infinity for the dual-number proof. |
| `deformation.py` | Local wedge and determinant orders, the exact first variation of a moving square, the dimension count, the incidence matrix and ramification examples. |
| `model.py` | Sparse expansion of the 18 equations and the earlier auxiliary substitutions. The auxiliary conditions are not additional model equations. |
| `bounds.py` | The three quadratic rows, their minor, two shortened slopes, both pencil substitutions and the degree products. |
| `jets.py` | A rational Taylor routine on a known graph, three obstructions, a singular chart and an exact monomial chain. |
| `triangle.py` | Input digests, two certificate checks by each verifier, label symmetries, all output tables and endpoint signs. |
| `mutation.py` | Eight types of changes to each record. Both verifiers must reject all 16 altered inputs. |

For custom rational data `deformation.split_factors` takes a, b, then the linear and constant coefficients of F, H, I, J, L, N, O. `incidence` uses ascending powers for the four sextics and the order A B F G H I J K L M N O for the constraints. The M block tests the two highest coefficients. `offsplit_gcd` and `bad_doubles` use the four entries x, y, z, w. Check the open model first. `jets.jet_test` uses zero-based row and column indices. It reports the first obstruction or a pass up to the requested order. Its examples use small orders, and it does not implement a general search for algebraic witnesses.

## Input and output conventions

The file `code/model.py` agrees with the model of GST v3.100. The v3.100 catalogue outputs `results/candidates.txt` and `results/survivors.txt` are the inputs under `data/` here. The SHA-256 of `GST_v3.100_distribution.zip` is `69ad2cb0e411b53f30407c475ad148ee2dd5a29e07bfc33688eb08aba982a4d6`. The two certificate programs agree with the copies in GST v3.98. The present integer records concern a different orbit. In the certificate file, (3,2,5) tests Y and (3,5,2) tests Z. Both records refer to the same three marks in (41).

Each line of `data/residual.jsonl` is an array holding the input row, profile, signed word, orbit, contrast vectors, weighted equations, weighted inequalities, comparisons and a final hypothesis. The final array lists the unmarked quadratic, three word positions, a squared-ratio exponent and a multiplier. Positions start at zero. Input row numbers start at one. Integer exponent balances eliminate the need to approximate logarithms. The records suffice for verification without repeating the search.

`results/triangle.tsv` refers to input rows. `results/survivors.txt` retains the input order after deleting the four excluded rows. `results/candidates.txt` gives the profile, residual degrees and count. `results/orbits.tsv` and `results/endpoints.tsv` use the new one-based row numbers. `results/charts.tsv` groups the 76 survivors by the order of A,G,K,B. C_G and C_K record the signs of L(0) and I(1), respectively.

## PDF integrity

Two clean directories each received two pdfLaTeX passes. The source digest, both log digests and the individual page hashes are in `results/pdf_check.json`. The distribution PDF is the standalone file retrieved after storage. Its bytes changed during storage. For all 19 pages, the extracted text and RGB samples at 100 dpi agree with both builds. Different fonts, TeX installations or renderer versions may change these hashes.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Clean builds A and B | 234,441 | `03cbd93bff535caed8a891ffa094c55a0335204a02385d3081cdfde138b0f1b2` |
| GST_v3.101_EN.pdf | 279,443 | `ca73620c275fba6b7080607ff561471d8f9b95d021067b9faf6af2c9f307d1fc` |

These checks cover computations, internal consistency and reproducibility. The manuscript supplies the arguments about fields, local rings, intersection multiplicities and real arcs. The DOI and links are checked as text. Registration and external review are outside the scope of the programs.
