# GST v3.86 · Preprint

Koji Okino · SD Lab LLC · 19 December 2026  
DOI 10.5281/zenodo.25330052

## Results

The first theorem extends the bound v ≤ 2n to degree seven. The second limits a hypothetical degree-eight exception to six multiplicity profiles. Their realizability remains open. Both statements use the hypotheses on real binary forms on page 1. The proof uses the small-defect implication and the low-degree and planar results of GST v3.85.

The English paper is GST_v3.86_EN.pdf. The source is paper.tex. PROOF_ja.md gives the Japanese proof with the same equation numbers. ZENODO.md contains the deposit fields. REVIEW.md summarizes the revisions, the second count of multiplicity profiles and the 14 proof checks.

## Reproduction

Run these commands from the extracted directory under 64-bit Linux. All Python programs use assertions. Use the default interpreter flags with bytecode caching disabled. The Python and C++ programs apply an address-space ceiling of 27,500,000,000 bytes and respect lower inherited limits.

The mathematical enumeration requires only the Python standard library. A second implementation uses C++17. The full replay also uses SymPy, PyMuPDF and a C++ compiler. The optional PDF rebuild needs a configured pdfLaTeX installation with the fonts and packages listed in paper.tex. The recorded environment used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6, MuPDF 1.26.11 and GCC 14.2.0.

~~~
sha256sum -c SHA256SUMS.txt
python3 -B code/count86.py
python3 -B code/audit86.py
python3 -B code/identities86.py
out=$(mktemp -d)
c++ -O2 -std=c++17 code/independent86.cpp -o "$out/gst86-check"
"$out/gst86-check" | diff - results/python86.log
~~~

For a single combined replay, put the archive and standalone PDF immediately above the extracted directory.

~~~
python3 -B code/verify86.py --archive ../GST_v3.86_distribution.zip --standalone ../GST_v3.86_EN.pdf --rebuild
~~~

Omit the two file arguments to check only the extracted files. Omit --rebuild to skip fresh TeX builds. The complete replay expects the recorded versions for exact log and rendering comparisons. The mathematical checks can also run separately. The --record modes are for regenerating records in a working copy.

## Reading the evidence

- code/profiles86.py lists all representatives. The degree and five singleton weights in each summary row of results/counts_detail.log precede the counts after 10, 25 and 45 planes and the orbit count. The indented rows give the full profile, word count and verdict counts.
- code/real86.py builds the sign conditions. code/count86.py compares its enumeration with results/python86.log, results/counts_detail.log and results/signed_words.txt. The two summary logs python86.log and cpp86.log have four columns giving n, profile, count after equation (12), and count after all additional tests.
- code/independent86.cpp generates the planes and representatives separately. It represents observations on 45 planes as bits and subtracts charges in parallel. It reads no saved data. Its summary must match all 40 rows, including those with zero words.
- Each line of results/signed_words.txt gives n, profile, verdict, the four-letter projection over A and B or a dash, and the signed word. The indices start at 1 in the order of equation (7). A negative sign describes the sign of the smaller class relative to its complement on the chosen lift. The first index is always positive 1. Each odd-order real root appears once.
- The verdicts contact, square, cross and alternation refer to (21), the case m = 0 in Section 6, the six restrictions following (23), and (24)–(27), respectively. The verdict open means that the recorded tests permit the order. It gives no existence certificate.
- code/audit86.py checks each recorded word by multiplying the observations by alternating signs according to position. Consecutive visible observations must then be opposite to avoid a charge. The closing observation also picks up the factor (−1) raised to the sum of the length and n. This checks admissibility of the listed words. It also reconstructs the nine census rows and all 40 representatives from residual degrees. The two full enumerations address completeness of the signed orders.
- code/identities86.py checks the polynomial identities, the five possible factors and Taylor divisibility for T13, and the exponent counts. Its last two coordinates d and e correspond to u and w in (17). code/doc86.py checks bilingual equations and tables, the reference, metadata, bookmarks, links and embedded fonts.

## PDF and archive integrity

The clean builds use pdfTeX 1.40.26 with the packages specified in paper.tex. code/rebuild.py fixes the date and runs two passes in each of two new directories. The distribution includes the exact standalone PDF retrieved from Library. The two builds must agree byte for byte. The distributed PDF can have a different internal representation. code/pdf_check.py compares text and rendered RGB pixels at 100 dpi on each page. The build logs record the source and both outputs. results/pdf_check.json gives the build and distribution digests and the page comparisons.

SHA256SUMS.txt covers every other archive member. The archive and the standalone PDF can be compared with the extracted files using the combined command above. No network connection is needed for verification once the listed software is present.
