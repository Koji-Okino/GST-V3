# GST v3.91 · At Most Three Nonconstant Singleton Factors in Degree Nine for Five Binary Forms

Preprint · 20 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25384244

## Scope

If the gcd of the ten triple Vandermonde products has degree greater than 18 under the hypotheses of Theorem 1, the total singleton degree is two or three. For three, every pair factor has degree one or two. The reduction leaves 11 profiles and 1,366 signed cyclic orders. The existence of a degree-nine example with v = 19 remains open.

The input files in data/ are byte copies of results/candidates.txt and results/survivors.txt from GST v3.90 (DOI 10.5281/zenodo.25361330). Their digests are pinned in code/verify.py. The previous catalogue is assumed in the paper. This package checks the reduction from that catalogue.

The English paper is GST_v3.91_EN.pdf, with source in paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md gives the deposit fields. REVIEW.md provides a checklist for the proof and computations.

## Interpreting the retained orders

Of the 1,366 orders, 1,228 have at least one applicable test and pass every applicable test. The other 138 have no applicable test among the 15 choices of quartet and target. Their profiles are 110001123222121 (52), 110002122212122 (34) and 111001122212212 (52). The two requirements for use of a test are a positive total endpoint count and the certification of every selected residual by the sign rule in Section 3.

| Applicable tests per order | Orders | Passing lists stored |
| ---: | ---: | ---: |
| 0 | 138 | 0 |
| 1 | 352 | 352 |
| 2 | 208 | 416 |
| 3 | 382 | 1,146 |
| 4 | 74 | 296 |
| 5 | 190 | 950 |
| 9 | 22 | 198 |
| Total | 1,366 | 3,358 |

Each listed test has one passing placement. The placements for a word can differ from test to test. A realization would have to satisfy all the necessary conditions simultaneously.

## Reproduce the calculations

Run from the extracted directory under 64-bit Linux or WSL with Python 3.12. The integer enumeration uses only the standard library. The document tests use PyMuPDF 1.26.6 with MuPDF 1.26.11. Leave assertions enabled. The drivers respect an address-space limit of 27,500,000,000 bytes or any smaller existing limit.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/run.py
    python3 -B code/documents.py
    python3 -B code/regression.py
    python3 -B code/pdf_check.py

The recorded run used Python 3.12.16. The first command checks every file except the manifest itself. The mathematical driver regenerates the seven reduction tables and the coverage table in memory and compares all eight byte for byte. A second implementation repeats the enumeration. The driver compares the two remainders for every stored failure and for the chosen passing list for every applicable test on a retained order. To write fresh copies of the tables elsewhere, supply a new directory to the verifier.

    python3 -B code/verify.py --export ../fresh-tables
    python3 -B code/coverage.py --export ../fresh-tables/coverage.txt

To reproduce the English paper with pdfLaTeX, use a new output directory and the fonts and package versions in the two TeX logs. The builder performs two passes in each of two clean directories, with a fixed source date. Different TeX installations can yield different bytes.

    python3 -B code/rebuild.py ../fresh-build
    python3 -B code/pdf_check.py ../fresh-build

The distributed PDF is the copy retrieved from Library. Its byte stream differs from the two identical local builds. The extracted text and RGB rendering at 100 dpi match on every page in the recorded environment. See results/pdf_check.json for the file digests and page comparisons.

## Reading the data

The two candidates.txt files give the 15 split degrees, the 10 residual degrees and the order count. The two survivors.txt files and results/excluded.txt give the profile and signed order. The input is in data/ and the output is in results/. All line numbers below start at one.

* flow.txt lists the profile, residual degrees, input, excluded and retained counts. Zero rows are retained in this comparison table.
* four.txt assigns each of the 56 words to the pair of marks selected by (9).
* certificates.txt contains the input line number, profile, word, number of endpoints, quartet, two edges of P, two of Q, two of T, m, h and number of different event lists. It stores the first failing test per excluded word.
* events.txt contains the input line number, event list, angle increment Delta in units of pi/4, K+ K-, n+ n-, c+ c-, r+ r- and the reason for exclusion. The reason is negative if a remainder is negative and hidden if the second inequality in (19) fails after both nonnegativity tests pass. Count event lists separately within each certificate.
* coverage.txt gives the input line number, profile, word and number of applicable tests. Then one field per test gives the quartet, the two target edges concatenated and one passing event list, separated by slashes. For example, 2345/2534/aaTPTT denotes quartet 2345, target (25,34) and list aaTPTT. Of the other matchings in lexicographic order, the first supplies P and the second Q. A zero count leaves no further fields.
* In an event list, P, Q and T are marks of the three pair products. The letters a and b are endpoints from the two residual products. Other marks are used when constructing the windows but do not occur in the reduced list. The first endpoint enters a cut. Both colourings are tried and any colouring placing a target mark on a cut is rejected before storing lists.

## Verification code

* four.py checks the direct three-mark reduction in Section 2.
* winding.py implements the quadrant count, including all possible orders within elementary gaps.
* verify.py verifies the input and generates the seven text tables.
* independent.py reverses the matching roles and counts turns between coordinate axes on each branch without importing the other implementation.
* crosscheck.py recuts at every cut entry, exchanges the two selected matchings and checks both worked examples.
* coverage.py compares the two sets of eligible tests, regenerates one passing list per test and checks its placement and remainders with the other implementation after exchanging the matchings.
* documents.py checks the metadata, 22 shared displays, 21 equation numbers, 17 comparison rows, bookmarks, hyperlinks and embedded fonts.
* regression.py modifies temporary copies and checks the response to nine changes. It never modifies the supplied inputs or results.

Both programs use the same analytic criterion. Their agreement checks the enumeration conditional on that criterion and the input catalogue of GST v3.90. Sections 2–4 of the paper give the analytic arguments.
