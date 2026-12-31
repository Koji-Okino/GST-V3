# Generative Structural Theory v3.180 — Third Laurent Coefficients at Semigroup Gaps and Recovery of Five Binary Forms

Preprint • Final distribution • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25721065

The English paper is GST_v3.180_EN.pdf. Its 39 pages contain four theorems, two lemmas, one proposition and one corollary. The source is paper.tex. PROOF_ja.md has the Japanese proofs, with the same 77 numbered displays. ZENODO.md supplies the deposit fields and seven direct references.

## Reading the results

- Pages 3–18. Theorem 1 is an equivalence for gaps q above m, with e at least 4, m greater than e and e not dividing m. It tests membership of the third coefficient in the ideal plus the one-dimensional space of possible degree-two multiples of the first coefficient. Two trace arguments have different roles. The monic polynomial trace gives the exceptional identities. The complete intersection functional excludes every other coprime case. Lemma 2 gives a classification for all e at least 3. Proposition 1 requires explicit hypotheses. Corollary 1 narrows possible failures at total excess three. The general equality question remains open.
- Pages 19–27. At gap six and residual degree four in degree fifteen, 111222422422332 is excluded over the reals. Only 111224422422330 remains. The three real pair patterns in (46) are necessary conditions. Their existence is open.
- Pages 28–33. Theorem 3 lowers the upper bound from seven to six at IDs 13, 16, 47, 48 and 49. The criterion on page 32 concerns arbitrary quadratic families satisfying the indicated identity.
- Pages 34–38. For ID 2 a single outer record invariant under the involution fixing the roots of the central record rules out eight completions. The general upper bound remains eight in IDs 2, 29 and 30. The bound of one on the dimension up to projectivity for ID 2 is inherited from v3.179.

## Changes since research draft 01

The four theorem statements, classification tables and numerical upper bounds are unchanged. The paper now derives the full recurrence after (1), specifies the surviving factors before (12) and defines the offset in (27) using only the first three possible weights. The paragraph following (38) identifies the factors that must be nonzero. The last case of (43) has a shorter certificate. The restrictions after (47) include the separate case s = d = 1.

In the first draft the last test in the finite algebra calculation was the mixed equation 2u j0 − r q = 0. It too follows from the two scaled vector equalities on page 36. This distribution uses exactly the fourth equation in (71), 2v1 j0 − s q = 0. Seven ranks changed. Three rose from 12 to 16, two fell from 92 to 88 and two fell from 68 to 64. All thirty algebras still give direct ideal membership. The logs in this distribution refer to the corrected implementation.

Additional checks use different calculations of selected steps. They share the mathematical hypotheses in the paper. The tests do not constitute independent peer review or reprove every cited theorem.

## Reproduction

Use Python 3.12.16 with SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6 to match the tested environment. Extract the ZIP into an empty directory. Run either command there. For the second command place the ZIP one level above the extraction.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.180_distribution.zip
~~~

The ZIP has 46 files. The runner verifies the 45 digests in SHA256SUMS.txt and compares the standard output of fourteen checks with results/*.log. The archive option checks every member name and byte. Enable assertions and keep the extraction free of extra files. The code enforces an address space ceiling of 27,500,000,000 bytes per process where RLIMIT_AS is available. Apply an equivalent external ceiling on other systems. PYTHONSAFEPATH=1 is supported.

| Script in code/ | Purpose |
| --- | --- |
| third180.py | Generate the parity systems (13)–(15) from (8)–(11), check the pivots, compute both resultants (17) and check positivity |
| weights180.py | Test four exceptional kernels, four polynomial minors for all shifts, five high-variable matrices and fourteen small cases in Lemma 2 |
| ranks180.py | Independent finite coefficient recurrence and rational linear algebra for Theorem 1 and Lemma 2 |
| direct180.py | Check 22 socle moments and recompute the four exceptional ranks, four shifted minors and 19 high-variable matrices from unscaled coefficients |
| ord180.py | Test the four rows of (33) by transitions of the order and the signs of two rational expressions |
| quartic180.py | Compute both quartic quotients, the odd coefficients, the fourth-power tests, the resultants and the exceptional ideals on pages 24–25 |
| wind180.py | Use the order routine from ord180.py and the real degrees of two rational maps to verify the three patterns on page 27 |
| reverse180.py | Generate the real multiplicities afresh, traverse orders backwards, count between critical points and recompute the two eliminations by cross multiplication over the rationals |
| lift180.py | Check the coordinate changes, the lifted linear combination and the rank obstruction for IDs 13 and 16 |
| conic180.py | Verify the two planes, the conic and both mixed coefficient systems for IDs 47–49. The log uses d,n for the two scalars called Delta and eta in (60) |
| eight180.py | Construct the pencil, the ten quadrics, the projection by the first variation of a norm and the thirty exact quotient algebra tests |
| norm180.py | Compare four scaled remainders with pseudo-division, check (71), test seven resultant formulas and compare the norm variation with 48 exact resultants |
| tables180.py | Check five inherited inputs, regenerate the 5166 record choices and compare the five output tables |
| documents.py | Check metadata, proofs, tables and PDF content including optional fresh builds |

### Supplementary checks of the local calculations

For Theorem 1 the independent rank calculation covers 4 through 8 for e, m above e and at most 16, and gaps q above m and at most 24. It checks 305 gaps. Among the dependent cases there are 5 at f, 7 at f minus e and 10 at f minus m. The other cases comprise 191 coprime and 92 noncoprime cases. For Lemma 2 it covers 3 through 12 for e and m above e through 2e + 6, giving 120 ranks. Both ranges omit multiples of e. Only the symbolic derivations and the specific finite cases in the paper are needed for the general proofs.

The 22 moments in direct180.py concern the actual dependent examples from this finite range. They illustrate the maximal length argument. The general contradiction uses (8)–(17). For the four families in (23) only the two columns involving the highest variable vary with the shift, both linearly. After normalization the determinant has degree at most two. The second calculation evaluates it at shifts 0, 1, 2 and 5.

### Real paths and exceptional fibers

| Test | Input and restriction | Result |
| --- | --- | --- |
| (33), first two rows | 2224 and 950 multisets with a balanced double pair mark | 688 and 400 traversals before requiring a positive singleton residue, then zero in both cases |
| (33), last two rows | 14 multisets with the split sextic fibers and 15 with the prescribed real marks at 13 | Neither group admits a traversal |
| (46) | 315 multisets with no real marks at 13 or 23 | 1156 traversals, 232 after the extra signs, 200 after the signed counts over zeros and poles |
| Relabelling | 12 labelled real pair multisets under the exchanges of labels 1 and 2, and 4 and 5 | Three representatives, with 6, 38 and 6 traversals apiece for each of four labellings |

A traversal is a necessary order and sign pattern. The counts do not certify a rational map or a tuple of forms. For (43) at x = 2 and h = 3 the two sextics are recomputed after specialization. Their gcd is one over the rationals. The two implementations start from the same constraints and use different forms of the quartic quotients.

### A short path through the elimination

Run python -B code/eight180.py to reproduce Section 4 alone. The second column of the adjugate, indexed by 1 in Python, supplies the first projection. Its vanishing is allowed. In the quartic algebra the letter k in the code is reused for the eigenvalue in (68). The projection does not divide by the leading coefficient of the residual quartic in the square of the remaining middle coefficient. The four degrees in (74) are 45, 35, 37 and 29. The exceptional plane equation is handled over the Gaussian rationals.

In the last algebra the internal variables l,t,c represent the eigenvalue, the nonzero middle coefficient and c. The reported field degree, middle degree and algebra dimension specify the size of each calculation. The last list gives the powers used for the membership tests. Each is one. Full rank permits early termination. The largest algebra has dimension 96. Zero columns cannot furnish valid normalized records, and an admissible eigenspace must supply at least one nonzero column.

For (73) the script also verifies the row determinant against the resultant over the integers. Writing d for the degree of L in w, the first row represents a4^(d−3) L modulo Z. The three shifts contribute a4^6. Since the norm is Res(Z,L)/a4^d, the determinant is a4^(3d−6) Res(Z,L). The check is a polynomial identity, so it also covers vanishing leading coefficients. Here d is 16 or 25.

The second computation uses all four adjugate columns in each of the thirty algebras. It constructs them from the characteristic polynomial, reduces powers of h t and forms Sylvester determinants. It checks equality of row spaces and containment of all four validity vectors. The triangular quotient, basis and rational rank routine are shared with the primary computation. The additional 48 tests in norm180.py use a fixed, fully specified set of quartics, including 24 with repeated factors. These are supplementary tests of (72).

## Tables and provenance of inputs

The source archive is GST_v3.179_distribution.zip, SHA-256 02e77a598a82c6ad632d0b641aa94790b75399cb0eec3981cf8e6a70c24b10a6. The five files in data/ are byte copies from this archive, four from its results/ directory and minimum163.txt from its data/ directory. Their digests are fixed in tables180.py. Stable IDs follow v3.178. In a separate working copy, python -B code/tables180.py --write regenerates the following tables.

| Output in results/ | Data rows | Meaning |
| --- | ---: | --- |
| gap180.tsv | 455 | One new exclusion labelled real, 50 retained in the residue test and 404 outside. There are 454 survivors, 191 of degree twelve and 263 of degree fifteen |
| boundary180.tsv | 55 | 54 cases in degree twelve at residual degree eight and one in degree fifteen at residual degree four |
| five180.tsv | 5166 | Upper bounds before and after Theorem 3 with the original IDs for previous high bounds |
| seven180.tsv | 40 | 37 choices at seven, of which 24 have the two projectivities, and three at eight |
| improvements180.tsv | 5 | The five updated choices with both centers and the method |

## Rebuilding the paper

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.180_EN paper.tex
~~~

The first command compares the visible page contents and URI links. The second also checks the binary SHA-256 before C2PA metadata was added. Use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts for that check. Other versions, including 1.40.25, can produce different bytes even when the page checks pass. A content match alone does not establish byte identity.

~~~sh
python -B code/documents.py ../A/GST_v3.180_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.180_EN.pdf ../B/GST_v3.180_EN.pdf
~~~

The standalone PDF and the copy in this ZIP are identical. The stored PDF includes C2PA provenance metadata. The comparisons check the full extracted text, URI targets and positions and RGB pixels at 100 and 200 dpi on each of the 39 pages.

| Object | SHA-256 |
| --- | --- |
| Both original builds | c228e702eda86dd31354a750493553c436ad62654b60c08a22d14dec309cd682 |
| PDF with C2PA metadata | 4817bdb3e7b83fd8356a2fa3b5f851d17a37c05e4ee86d5d489c2a1e957e9629 |
