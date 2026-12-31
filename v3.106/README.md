# GST v3.106 | Preprint

Projection Heights and Moving Roots for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 21 December 2026 · DOI 10.5281/zenodo.25450215

The English manuscript is GST_v3.106_EN.pdf (28 pages). The source paper.tex and PROOF_ja.md have the same 77 numbered displays, keeping the numbers (1) through (63) and adding 14 lettered entries. ZENODO.md contains the registration text. REVIEW.md describes the checks, their scope and the changes from the reviewed text.

## Results and scope

At transcendence degree one with exactly ten moving roots, three or four quadratic splits must each have two distinct moving roots. The tests leave at most 47 movement vectors. Quartic projections remove 37 of the initial 141, height comparisons remove 35 of the next 104 and orders at stationary marks remove 22 of the next 69. A feasible height assignment establishes consistency of the tested inequalities. Existence of a realization, exclusion of ten moving roots and finiteness remain open.

| Moving double root | Full quadratics | Entering the final test | Excluded | Remaining |
| --- | ---: | ---: | ---: | ---: |
| No | 3 | 9 | 0 | 9 |
| No | 4 | 40 | 18 | 22 |
| Yes | 3 | 12 | 0 | 12 |
| Yes | 4 | 8 | 4 | 4 |

With a double root at transcendence degree one, primitive exterior degree six forces the slope product into the open interval (-3,9). The three minimal syzygy degrees of the nonic column are 3,3,3. Under these hypotheses the projective quintic row determines the projective nonic column in fixed labelled coordinates.

For the full model the fourteen additional threefolds at the second cubic cut contribute 52 in degree times length. They lower the bound from 30,888 in v3.105 to 30,420. Each tangent ratio has fibers of size at most 106,470. The upper bound of 136,890 for the entire normalized labelled real set assumes finiteness.

## Revision history

The preprint retains the mathematics of draft 02, which integrates the stationary-mark lemma, projective recovery, the generic jet calculations and four further planes. The checks for earlier texts apply only to those texts. The source archives below identify the versions used here. Replay requires none of the previous archives.

| Source archive | SHA-256 |
| --- | --- |
| GST_v3.106_research_draft_01.zip | 9d69929988816a5112ca2e0ebd75f8713dbf8383daf43d785d2f1703281d15c9 |
| GST_v3.106_revision_proposals.zip | 75462d7835225fa540660b8e663e3f9ad0176d6452a0b97966a6453a5442d328 |
| GST_v3.106_research_draft_02.zip | b41e3bb4ecc49bed838dce29d54388eb1d3fa0b3e323865430e02a8fdd150f8e |

For each of V4, V5 and V6, identities.py reports ranks before and after adjoining the second Taylor column. The first eight rows give 7 and 7. Adding the two test cuts gives 9 and 9. Using all seventeen rows gives 9 and 10. The argument after (52a) uses two cuts. See REVIEW.md for the distinction.

## How to read the data

1. The input distribution is GST_v3.105_distribution.zip with SHA-256 459f617435bab0f610f882275742ef9a37dcdb7222e44925f0bbb03e71a8d88b. The file data/source_sha256.txt identifies it and the 13 files inherited byte for byte. Earlier statements are used as cited in the manuscript.
2. The 48 signed orders and their 14 classes are in data/survivors.txt and data/orbits.tsv. The 212 assignments under the double-root hypothesis are in results/f_assignments.tsv. The inherited enumeration in results/motion.tsv has 358 data rows. Of 151 rows in results/final.tsv, only the 141 marked retained enter this study.
3. Read every movement vector as a string of nine digits in order ABFHIJLNO. Preserve leading zeros. The epsilon field records a moving double root. For epsilon zero a stationary double root is allowed. The column full lists labels with digit two.
4. In results/pencil.tsv each of the 141 inputs has one row. A dash indicates no center of zero remaining degree. Each degree is followed by the plane labels outside the center. The reason and witness fields distinguish graph, product, pencil-cubic, q-degree and q-cubic. For 112202011 both centers are shown, separated by a vertical bar. There are 38 occurrences and 37 distinct exclusions.
5. In results/decision.tsv the stages pencil, height and retained partition the same inputs as 37, 35 and 69. This intermediate subset is results/remaining.tsv. A height exclusion has one weight per used inequality in data/heights.json. A retained row has one nonnegative integer per height variable, including every plane. The field witness_size counts keys in that entry. Missing split variables have height zero.
6. A key lower.P.C uses the alphabetically first line C attaining the maximum for plane P in (23). The other names are pos.X, upper.P, arrow.P.Q and identity. For a rejection, adding the weighted inequalities gives zero on the left and a positive integer on the right. For a retained vector, direct substitution verifies every inequality. No numerical tolerance is used in verification.

7. For all 69 intermediate rows, results/transfer.tsv reports the decisions from (25a) through (25e). The keys transfer.pi.nu.rho.factor in data/transfer.json use the three named planes and either a moving factor or res for the residual. The 155,811 extra rows count distinct labels even when two inequalities coincide. The terms field counts the keys in the certificate or assignment.
8. The final list is results/remaining47.tsv. The two pairs of vectors at epsilon one with four full labels are listed in Section 3. The 48 signed orders and 14 classes in the input concern a different count.

## Reproduction

Use a clean extraction with Python 3.12, SymPy 1.14.0 and PyMuPDF 1.26.6. The recorded Python version was 3.12.16. Run commands from the extracted root with assertions enabled. The scripts run serially. The limit module caps process address space at 27,500,000,000 bytes where RLIMIT_AS is supported. On systems without this API use the same ceiling externally. All temporary output for replay goes outside the distribution.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py

Optionally pass the preceding v3.105 distribution ZIP as the argument to replay.py to compare the 13 inherited files directly. Pass GST_v3.106_distribution.zip to manifest.py to check all members against the extraction. The manifest excludes only itself.

The replay compares 20 logs and eight TSV files. The first seven jobs recover the prior sign, motion, interpolation and model inputs. The new jobs verify all center calculations, height certificates, polynomial signs, syzygy equations, local lengths, bound arithmetic and documents. The second height check uses indicator bits, permutation minors and sparse sums. It verifies the center flags and the 104 height certificates. The detailed quartic tests are in pencil_check.py. The programs transfer.py and sparse.py verify the final stage with separate implementations. Both verify integer witnesses. The lemma linking those finite inequalities to heights is proved in Section 3.

The optional scripts search.py and find.py use SciPy 1.17.0 and NumPy 2.3.5 to find candidate witnesses. Both are outside the verification path. If used, send their output to a separate location. Different solvers can find different valid witnesses. The integer verifiers read the two archived JSON files.

    python -B code/search.py > ../candidate_heights.json
    python -B code/find.py > ../candidate_transfer.json

The sign checker expands the determinant and all substitutions over the integers. The first family script diagonal.py checks the plane Gamma. The next two scripts diagonal_family.py and diagonal_last.py check V1 through V8 and Gamma prime. In the family log the residual row is numbered from zero in the selected ten rows. It is followed by the signed minor, leading coefficient and length. All three programs import the same equations via lifted.py. The script identities.py checks the cubic columns in (40a), the second Taylor obstruction at V4 through V6 and the unspecialized initial forms at Gamma prime. The script four_planes.py checks the additional chart identities, four elimination minors, the two column orders in (57c) and the residual forms. The algebraic arguments for recovery, closure, genericity, persistence under cutting and real-fiber estimates are in the paper.

## PDF provenance

The stored distribution PDF was read back and used unchanged inside this archive. The PDF bytes changed in storage. Both builds match its extracted text and RGB pixels at 100 dpi on every page using the recorded renderer. This comparison makes no claim about equivalence of all PDF internals.

| Object | Bytes | SHA-256 |
| --- | ---: | --- |
| Distribution PDF | 312414 | 6b88b4640a3306b89b397e18c1fccd5b949619093d0843d374fd93a0d4092457 |
| Clean builds A and B | 263488 | 1fd56a6e88d9f7167b1606de1b501764f41ab23aed10c675205542d5a2ceb257 |

Use pdfLaTeX with the packages named in paper.tex and a new directory outside the archive. The build script uses SOURCE_DATE_EPOCH 1797811200, UTC and two passes per build. Exact bytes may depend on the engine, package versions and fonts. The two logs are in results/tex_build_A.log and results/tex_build_B.log. The comparison record in results/pdf_check.json contains per-page digests and version numbers.

    python -B code/rebuild.py ../build106
    python -B code/pdf_check.py ../build106

The second command checks both clean outputs against the archived TeX output digest and checks text and pixels against the distributed PDF. Registration or publication of the supplied DOI is outside these tests.
