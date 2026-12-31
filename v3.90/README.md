# GST v3.90 · All Ten Pair Factors Are Necessary in Degree Nine for Five Binary Forms

Preprint · Koji Okino · SD Lab LLC · 20 December 2026  
DOI 10.5281/zenodo.25361330

## Result and scope

For five distinct real binary forms of degree nine with one form zero and gcd one, a constant pair factor forces v at most 18. The argument excludes all 878 signed cyclic orders from the eight profiles with a missing pair, plus 16 orders with all ten pairs. The remaining 17 profiles comprise 2,930 orders. Whether any are realizable remains open.

The proof takes the 25 profiles and 3,824 words of GST v3.89 (DOI 10.5281/zenodo.25361301) as input. The two files under data are byte copies of that distribution's results/candidates.txt and results/survivors.txt. The scripts check the further reduction in this paper.

GST_v3.90_EN.pdf contains the English paper, with source in paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit fields. REVIEW.md lists the mathematical and computational checks.

## Guide to the proof

For the 132 orders in Section 4 the residual degrees for pairs 34, 35 and 45 are 2, 0 and 2. For each of the two possible cubic divisors of F, the calculation imposes a cubic remainder condition on P and a quadratic remainder condition on L. Equation (11) leaves one exceptional parameter. Page 7 excludes it by signs at marked roots. Page 8 gives a second exclusion using a polynomial square modulo seven. Page 9 specifies the row order for the Sylvester determinant in (13).

Sections 5 through 9 treat the smaller families and count unrecorded multiplicities. Section 10 reduces the last 112 orders to 14 representatives and checks an inequality on 720 rational rectangles. Section 11 gives the remaining profiles.

## Reproduction

Run the following commands from the extracted directory under 64-bit Linux or WSL. The recorded environment uses Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Keep assertions enabled. The calculation and build drivers apply an address-space ceiling of 27,500,000,000 bytes per process, respecting any smaller existing limit. The mathematical tests use integer, rational and symbolic arithmetic.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/run.py
    python3 -B code/documents.py
    python3 -B code/regression.py
    python3 -B code/pdf_check.py

The manifest covers all other files. The calculation driver runs nine scripts. The document checks compare the parallel displays, Section 2 table, representatives, final profiles, PDF tags, links and fonts. The regression checks deliberately change temporary copies of the two manuscripts or one program and require rejection in each of five cases. The PDF checks use the renderer versions above.

The full drivers use the Unix resource module. The independent integer computation for (11) and the exclusion modulo seven also runs with standard Python 3.8 or later on Windows, using the local Python command.

    python3 -B code/audit132.py

## Rebuilding the English PDF

The sources use pdfLaTeX, TeX Live 2025/dev/Debian, pdfTeX 1.40.26, standard LaTeX packages and the Palatino, Helvetica and Courier families. The following commands build twice from scratch and check the results. Choose a new directory outside the archive.

    python3 -B code/rebuild.py ../fresh90
    python3 -B code/pdf_check.py ../fresh90

Both original builds of paper.tex gave identical bytes. Storage rewrote the standalone PDF. The copy retrieved from storage is included unchanged in the archive. The extracted text and the RGB pixels at 100 dpi agree with both original builds on all 27 pages. The digests and renderer versions are in results/pdf_check.json. Exact PDF bytes can depend on the TeX environment.

## Reading the data

Each candidates.txt row has three fields. The first gives the five singleton degrees followed by ten pair degrees, the second gives the ten residual degrees, and the third counts the signed orders. Pair order is 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Keep leading zeros. The survivors.txt rows give a profile followed by a word. Letters A to O name the fifteen splits in equation (2), with case encoding the sign.

- code/verify.py checks both input digests, parity, degree data, normalizations, assignments to proof cases and output tables. code/branches.py implements (14) and (15).
- code/normal.py checks the square identities, both mixed determinants, the signed cofactors, the evaluations modulo seven, the minor, the kernel and both Sylvester determinants. code/audit132.py checks (11) again by integer interpolation and recomputes the first adjugate column and the nonsquare modulo seven.
- code/check24.py checks the lists and split data for Sections 5 and 6. code/check8.py checks the eight orders of Section 7 and the two resultants.
- code/extra.py checks the unsigned normalization and identities of Section 9. code/orbits.py verifies all fourteen orbits in Section 10. code/end.py and code/coefficients.py verify the final identities and the rational bounds.
- results/exclusions.txt gives one reason per excluded word. The tag profile refers to the proofs in Sections 2 through 7. The tags hidden and variation give the quartet and common degree in Section 8. The tags singleton-F and singleton-G refer to the single pair letter type among F, G and J in Section 9. The tag quartic refers to the last 112 orders excluded in Section 10.
- results/last112.txt is an intermediate list, disjoint from results/survivors.txt. Each line of results/orbits.txt is an unsigned representative with I removed at the cut. The displayed choices are checked against the signed orbits.
- results/rectangles.txt gives i, j, T and the bound of (27) in reduced rational form. A zero in the last field marks a cell with T at most zero. These 131 cells are impossible because J must be positive. The remaining 589 cells have bounds below 91/100.
- results/reproduction.log and results/documents.log record the two verification runs. The archived TeX logs and the PDF evidence accompany them. results/regression.log records the five negative tests. The input digests are checked in code/verify.py.
