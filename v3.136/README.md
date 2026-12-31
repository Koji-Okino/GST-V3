# Generative Structural Theory v3.136 · Preprint

Koji Okino · SD Lab LLC · 25 December 2026  
DOI 10.5281/zenodo.25567964

The English paper and its source are GST_v3.136_EN.pdf and paper.tex.
PROOF_ja.md gives the Japanese proof with the same 50 numbered displays.
The preprint has 21 pages, six sections, three theorems, one proposition and four references.
ZENODO.md contains the bibliographic record. REVIEW.md follows the evidence for each result.

## Results and scope

Theorem 1 excludes all twelve remaining eight-mark orders when there is one double root. The twelve remaining six-mark orders form six pairs under the displayed reflection. Additional identifications or exclusions are possible. Proposition 1 reconstructs the normalized differences from eight parameters in the H chart and its reflection.

Theorem 2 computes the open scheme cut out by four necessary equations. Its rational coordinate ring is a field of degree 262. Theorem 3 applies a further necessary rank condition. None of the 262 points supports a length-three fiber on the constant branch. The general length-three question and the existence of a real configuration remain open.

## Reproduction

The recorded environment used Python 3.12.16, python-flint 0.9.0, SymPy 1.14.0, PyMuPDF 1.26.6 and MuPDF 1.26.11. Run the following commands in the extracted directory. Use a separate environment outside this directory. Preserve the assertions and avoid generating bytecode in the extracted tree.

~~~sh
python -m pip install -r requirements.txt
python -B code/manifest.py
python -B code/replay.py --full
~~~

The manifest check requires exactly the listed files plus SHA256SUMS.txt. Supply the path to the original ZIP as the optional argument of manifest.py to compare every member as well. Replays run one program at a time. They compare standard output with results/*.log after line-ending normalization. The integer resultant calculation writes progress to standard error. The default selects the nine standard checks. The flag --supplement selects the other six. The flag --full runs these fifteen. Use --audit for the three separate checks below.

Use a computation ceiling of 27,500,000,000 bytes. The programs set a per-process soft address-space limit up to this value where RLIMIT_AS is available. A smaller system limit continues to apply. Enforce the aggregate ceiling at the host level and run the checks sequentially.

## Standard checks

| Program in code/ | Evidence |
| --- | --- |
| square136.py | Rebuild the double-pole tests and verify eleven integer identities with nonnegative square terms. |
| simple136.py | Rebuild the simple-pole certificate at G for AlGkImBi. Test the final list of twelve words. |
| endpoint136.py | Verify the H-chart contrast relations, signs, products, coefficient comparisons and both determinants used in reconstruction. |
| determinants136.py | Obtain both 14 by 14 determinants from the four quadratics. Divide exactly and compare all coefficients of C, E and Y. |
| resultants136.py | Interpolate both integer resultants. Verify the complete primitive gcd and its factorization (29). |
| special136.py | Check the six exceptional factors by exact division, a modular gcd bound and exact octic gcds. |
| field136.py | Check both irreducibility tests, the sum gcd, the point, open conditions, Jacobian and affine minor. Verify that (45) is affine and has vanishing linear term at the point (38). |
| documents.py | Match numbered displays, certificate counts, word tables, metadata and bibliography. |
| pdf_check.py | Check source and archived builds against the delivered PDF and recorded page digests. |

## Supplementary checks

| Program in code/ | Method |
| --- | --- |
| dense136.py | Reverse-series expansion, dense cubic identities and comparison of all original test columns for the eleven orders. |
| series136.py | Reverse-series comparison of every test at the simple pole and all 819 coordinates. |
| images136.py | Verify squarefree image polynomials of degrees 131 and 262 modulo 1,000,003. |
| modular136.py | Recompute both projections by forward differences starting at 100 modulo 1,000,003. Check the degree-730 gcd. |
| direct136.py | Use a separate extension-field representation and direct monic remainders at six nonzero scales to reconstruct the affine minor. |
| lift136.py | Compute the Jacobian by differences of step 2287 modulo its square. Correct all four coordinates through the seventh power and check the four equations and the degree-131 factor at each step. |

The lift check illustrates the first six corrections. The argument in Section 5 constructs compatible solutions at every precision. The proofs use the checks together with the stated mathematical arguments.

## Three additional checks

Run these from the same directory. Each program can also be run separately as `python -B audit/NAME.py`. The following command compares all three outputs against the logs in audit/ and uses no external files.

~~~sh
python -B code/replay.py --audit
~~~

| Program in audit/ | What is recomputed |
| --- | --- |
| weights136.py | Increase each nonzero weight by one in a separate test. Recompute the entire sparse sum and the dense matrix product. Both methods detect each of the 5,992 changes. |
| bareiss136.py | Reuse the four polynomials from one135.py and reconstruct (21) by evaluation at three values of z. Keep w indeterminate and evaluate the determinants by fraction-free elimination at 159 and 155 negative values of t. Compare with (24) and (25). |
| cofactors136.py | Read C, E, Y and Psi directly. Interpolate the two integer cofactors by Newton differences on negative nodes, then check the products on all 5,987 nodes. Compare the coefficient hashes, compute four additional Sylvester determinants and prove the cofactors coprime by a degree-preserving reduction. |

The two integer resultant calculations share the FLINT univariate resultant routine. They use disjoint interpolation grids, different interpolation formulas and different proofs of the primitive gcd. The argument relating the checks to polynomial identities is in REVIEW.md.

## Data conventions

- orders135.json and orders136.json contain triples giving the representative, signed word and double split.
- square136.json records a triple followed by the pairs of vectors for the linear factors and a sparse list of index-weight pairs. The columns are the strict products, the equations and the extra square terms, in that order. Indices start at zero. For simple136.json the fourth entry is the pole index and the fifth is the list of weights.
- The search for the weights used floating-point linear programming. Verification uses integers and needs no optimization package. Each expansion tests a unit change in a selected weight.
- C.json, E.json and Y.json encode the three symmetric polynomials in (25) by triples of exponents of s and d followed by the integer coefficient. H131.json gives the coefficients of Psi in (29) in increasing order.
- In point136.json the key T denotes the monic modulus Lambda in (38). The keys w, R and z give the three other coordinates in the basis 1,t,...,t^261. These arrays are in ascending order modulo 2287. The digits in (38) and (50) are coefficients of 1 after arithmetic in the field.

## Optional checks against the four cited distributions

~~~sh
python -B code/priors136.py ../priors
~~~

Place GST_v3.121_distribution.zip, GST_v3.130_distribution.zip, GST_v3.134_distribution.zip and GST_v3.135_distribution.zip in the specified directory. Compare output with results/priors136.log. This step checks ZIP digests, 189 internal hashes, prior metadata, displays, selected inherited statements and their use in this version. It requires the external archives. All fifteen main checks and all three audit checks are self-contained once dependencies are installed.

The inputs used from earlier papers are the length bound in [1], the direction recovery and affine rank condition in [2], the fixed-ratio fiber bound and octics in [3], and the order tests, H-chart data and projection setup in [4]. In particular the present direction exclusion does not require recomputing a mixed volume or any prior boundary contribution.

## Typesetting

Use pdfTeX 1.40.26 with the packages and fonts recorded in results/tex_build_A.log. Run the following with a fresh directory name outside the archive.

~~~sh
python -B code/rebuild.py ../build136
python -B code/pdf_check.py ../build136
~~~

The first command typesets twice in each of two clean directories and compares the resulting bytes. The second also checks the recorded TeX output digest. The standalone PDF and the PDF in the ZIP are identical. The distributed PDF includes additional metadata. Its separate digest appears in SHA256SUMS.txt. The extracted text and rendered RGB pixels at 100 and 200 dpi must agree on every page. To compare text and pixels in another TeX environment, use the following command and report any difference in the TeX digest separately.

~~~sh
python -B code/pdf_check.py --visual ../build136
~~~
