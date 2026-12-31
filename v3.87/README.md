# GST v3.87 · The Twice-Degree Bound through Degree Eight for Five Binary Forms

Koji Okino · SD Lab LLC · 19 December 2026  
DOI 10.5281/zenodo.25361239

## Results and dependencies

Theorem 1 gives v ≤ 2n through degree eight under the hypotheses on page 1. In degree eight GST v3.86, Theorem 2, leaves six multiplicity profiles, all with v = 17. Sections 3, 5 and 8 exclude respectively three, one and two profiles. The new part of the proof operates on the six rows and requires no further enumeration of signed orders. The classification in GST v3.86 itself uses finite enumeration. We also use that paper's Theorem 1, its positivity statement (16) and the general facts in its Section 1.

Corollary 2 leaves v = 19 and 1 ≤ d ≤ 5 as necessary conditions for an exception in degree nine. The existence problem in degree nine remains open.

The English manuscript is GST_v3.87_EN.pdf. Its source is paper.tex. PROOF_ja.md contains the Japanese proof with corresponding displays and tables. ZENODO.md gives the deposit fields. REVIEW.md gives a checklist for the proof and explains the projective calculation in Section 7. The archive contains 24 files, including one PDF.

## Mathematical checks

From the extracted directory on 64-bit Linux, use Python 3.10 or later with assertions enabled. The programs respect any lower inherited address-space limit and apply a ceiling of 27,500,000,000 bytes. Run the checks in sequence.

~~~
python3 -B code/identities87.py
python3 -B code/profiles87.py
python3 -B code/degree9.py
out=$(mktemp -d)
c++ -O2 -std=c++17 code/cpp87.cpp -o "$out/check87"
"$out/check87" | diff - results/cpp87.log
~~~

- identities87.py uses SymPy to expand the identities, compute gradients, recover the monic cubic and calculate the discriminant and endpoint derivatives. It also checks the projective substitution after (24), its discriminant and exact cases with a single or double root at infinity. The five Python indices 0–4 correspond to labels 1–5. The program imports rebuild.py to set the memory limit.
- profiles87.py uses split incidence to check all ten difference factorizations in each row. It compares the factor multisets in seven choices of the quartic reduction. Each of rows 5 and 6 has 64 formal assignments to the six bits a_c and t_c. Equation (30) leaves eight and imposing (27) leaves none. As a control, omitting just the conditions for c = 3 in (27) leaves two assignments in each row. The checks concern the polynomial factors and the final parity equations. The location of the roots is proved in Sections 6 and 7.
- degree9.py uses integer arithmetic to enumerate labelled weights for d = 6 and 7 under (35), (36) and (38). All 50 and 30 remaining assignments respectively have a quartet violating the consequence of (37). These counts keep all label permutations. The computation examines no smaller d.
- cpp87.cpp regenerates the 45 planes of GST v3.86 and counts the signed words for the six given profiles using that paper's conditions (10)–(12). It fixes a positive first singleton 1 and retains both directions. Multiplying each visible sign by (−1) raised to its zero-based position turns a sign mismatch into equality of successive transformed signs. Closure uses the extra factor (−1) raised to the length plus the degree. Full split degrees enter the budgets, including unrecorded multiplicities. The program reads no word list. It does not rederive the six-profile classification.
- The columns of results/cpp87.log give the profile and count. In order, the counts are 8, 346, 680, 52, 276 and 1,080. For these six rows the counts after the sign test and after the additional tests in GST v3.86 coincide. The sum 2,442 counts combinatorial possibilities. Theorem 1 excludes all six profiles by the arguments in the manuscript.

## Checking the files and repeating the builds

The full replay needs Python, SymPy, PyMuPDF and a C++17 compiler. Fresh builds also need pdfLaTeX with the packages and fonts in paper.tex. The recorded versions were Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6, MuPDF 1.26.11, GCC 14.2.0 and pdfTeX 1.40.26. Exact replay compares versioned logs, PDF hashes and rendered pixels, which can vary with the installed software. The mathematical checks above can run separately.

Put the archive and standalone PDF in the parent directory of the extracted files. Run from inside the extracted directory.

~~~
sha256sum -c SHA256SUMS.txt
python3 -B code/verify87.py --archive ../GST_v3.87_distribution.zip --standalone ../GST_v3.87_EN.pdf --rebuild
~~~

Omit the two file arguments to check only the extracted files. Omit --rebuild to skip fresh typesetting. The --record options are for regenerating records in a working copy. No network connection is required after installation of the software.

The manifest covers every other member. The replay compiles the C++17 source in a temporary directory and compares all calculation outputs with the stored logs. doc87.py compares all 39 numbered displays, the unnumbered projective identity, the nonnegativity of k before (34), the data in three tables, the deposit fields and reference, PDF metadata, links, bookmarks and embedded fonts.

The two clean two-pass builds use the same source and fixed date. Their PDF bytes agree. The standalone distribution PDF has a different byte representation. The ZIP contains that exact distribution PDF. The build logs and results/pdf_check.json identify both representations. pdf_check.py compares extracted text and rendered RGB pixels at 100 dpi on each of the eleven pages. The computations check algebraic identities, enumerations and file consistency. The manuscript supplies the arguments about real roots, their multiplicities and their positions on projective arcs.
