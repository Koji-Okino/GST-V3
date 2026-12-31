# GST v3.89 · Root Comparisons and Twenty-Five Candidate Profiles in Degree Nine for Five Binary Forms

Preprint · Koji Okino · SD Lab LLC · 19 December 2026  
DOI 10.5281/zenodo.25361301

## Result and scope

Assuming the input reductions of GST v3.88 and the quadric theorem of GST v3.85, an exception to the twice-degree bound in degree nine needs at least nine nonconstant pair factors. Any missing pair has endpoints of equal singleton degree. The computation retains 25 profiles and 3,824 rooted signed words. They satisfy necessary tests. Existence in degree nine is open.

GST_v3.89_EN.pdf gives the English proof. Its source is paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit fields and REVIEW.md lists the mathematical and computational checks. No external service, network request or optimization solver is required to check the mathematical computation.

## Reproduction

Run in the extracted directory under 64-bit Linux or WSL, with Python 3.10 or later and GNU C++17. Use normal assertions. The programs apply an address-space ceiling of 27,500,000,000 bytes, respecting any smaller existing limit. Computations are sequential.

    python3 -B code/verify.py --calculation-only

This checks the input digest, regenerates the word stream, verifies its SHA-256 digest and checks each supplied witness. It compares the stage counts, example words, candidate table, final word list and summary byte for byte. It also compiles and runs a second quartet sign calculation. The sole mathematical inputs from earlier versions are the results cited in the paper. The 54 input rows are a byte copy of results/candidates.txt of GST v3.88. Their SHA-256 is 563e9441b1c88193fa642da5abf0bc2a4066e029d4697b7d2507fd939da99eed.

For document checks install PyMuPDF 1.26.6. The following commands also verify the manifest. Paths in options are relative to this directory. Replace parent paths if necessary.

    python3 -B code/verify.py --pdf
    python3 -B code/verify.py --archive ../GST_v3.89_distribution.zip --standalone ../GST_v3.89_EN.pdf --rebuild

The document checks recompute the eight rows of Section 9 from the 54 individual profiles. They compare both tables in the English source, Japanese proof and PDF. They also check that the exchange of labels in Section 3 preserves the two vectors and that the first certificate gives the four rank lists in Section 4.

The second command needs pdfLaTeX with Palatino, Helvetica, Courier, microtype, geometry, amsmath, amssymb, booktabs, fancyhdr, xcolor, hyperref and bookmark. It rebuilds twice in separate directories. Exact PDF comparisons depend on the TeX installation, fonts and renderer. See results/tex_build_A.log, results/tex_build_B.log and results/pdf_check.json. The distributed PDF and the PDF in the ZIP are byte-identical. The storage service rewrote the typeset PDF. Both builds of the TeX source give the same bytes, and their extracted text and 100 dpi RGB pixels match the distributed file on all 11 pages. The separate digests are in results/pdf_check.json.

To regenerate the short product witnesses as well, append --search-products. To preserve the intermediate streams append --work NEW_DIRECTORY. The default uses a temporary directory. An optional algebra check uses SymPy 1.14.0.

    python3 -B code/identities.py

The test environment used Python 3.12.16, g++ 14.2.0, pdfTeX 1.40.26 and MuPDF 1.26.11. The build script fixes the source epoch. The manifest lists every member except the manifest itself. Run sha256sum -c SHA256SUMS.txt to inspect it separately.

## Data formats

All indices of letters start at zero. The split order is 1 2 3 4 5 12 13 14 15 23 24 25 34 35 45. In data/input.txt and results/candidates.txt, the three space-separated fields are the split multiplicities, the ten residual degrees and the word count. Keep leading zeros. Program words.cpp reads only the first column, one profile per line. In its output, >profile introduces each block. Upper-case A through O indicate positive signs and lower-case a through o negative signs. Each retained word begins at positive singleton 1. Reversal and label symmetries are retained.

The 45 planes are the three families of Section 2 in that order. Use the first nonzero entry positive for each of the first two families and all permutations of the displayed third family. Sort separately within each family by increasing lexicographic order of the five coefficients.

* data/products.txt has one row per initial word, omitting headers. A zero passes the word. Other rows give r, x, y, the r plane indices of H, then the r plane indices of G. Plane indices here run from 0 to 44. check_products.cpp reconstructs both arcs, checks saturation and compares sorted ranks. The generator uses a separate prefix count. The first witness is 1 7 14 2 4. Its rank lists are enclosed in angle brackets in Section 4.
* data/logs.txt has one row for each of the 13,312 words retained by the product tests. Each nonzero row is a space-separated list of tag:weight pairs with positive integer weights. Decode tag = 400 f + 20 x + y. For f = 0 use (17) with i=x, j=y. For f from 1 to 45 use plane f-1 in (16). For f from 46 to 765 use row f-46 of data/quadrics.txt, numbered from zero. The latter forms are allowed only in the quadratic stage. For f positive and x=y=0 a lone tag certifies excess charges. Otherwise x and y must be distinct. A zero row passes the word. The checker reconstructs the inequalities and uses unbounded integers.
* data/quadrics.txt contains the 720 coefficient vectors of (24) in order 11 12 13 14 22 23 24 33 34 44. data/quadratic_logs.txt uses the same tag scheme for the 4,506 words retained after the two singleton tests. Both streams preserve the preceding order.
* results/products.txt gives profile, initial count, count after one plane, count after two planes. results/stages.txt gives profile and the eight counts of Section 9 in order. results/example.txt gives all 16 original words of (8). results/survivors.txt lists one profile and signed word per line. results/summary.txt includes counts by word length and missing pair. results/reproduction.log records a calculation including product regeneration.

## Optional discovery of other witnesses

For exploration, seek_logs.py uses NumPy, SciPy with HiGHS and SymPy. After a run with --work tmp89 one can use the following commands.

    OPENBLAS_NUM_THREADS=1 python3 -B code/seek_logs.py planes tmp89/retained.txt > tmp89/linear_suggestions.txt
    OPENBLAS_NUM_THREADS=1 python3 -B code/seek_logs.py all tmp89/post_residues.txt > tmp89/quad_suggestions.txt

The linear program searches for a nonnegative combination cancelling all variables and both log constants, adding the positive rows 2 log 3 minus 3 log 2 and 8 log 2 minus 5 log 3. The total weight on strict rows is normalized to one. Rational reconstruction on a proposed support can fail, and choices can depend on solver versions. Keep the supplied files for reproduction. Only the checks in check_logs.py justify exclusions. They do not import the search program. Neither the family of quadrics nor the supplied combinations are claimed to be exhaustive.
