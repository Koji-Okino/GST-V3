# Generative Structural Theory v3.186 — Minimum Monic Multipliers at Semigroup Gaps and the Fourth Laurent Coefficient

Final distribution • Preprint • 2026-12-30  
Koji Okino • SD Lab LLC • ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25757693

## Results and limits

The base field has characteristic zero. We keep the full universal quotient, including nilpotents. The first two sections assume a positive gap and a finite minimum. A minimum monic multiplier is unique under homogeneity and otherwise belongs to an infinite affine family. Theorem 1 identifies the first nonzero weight. Theorem 2 describes the full kernel. Theorem 3 gives the first perturbations and the minimal generators in the next weight. Higher generator counts remain open.

Theorem 4 concerns one coefficient when e is at least five and q exceeds m. It does not settle the general coprime conjecture. It treats all noncoprime cases, all coprime cases through minimum degree four and the family in (31). The ten polynomial computations in (50) are part of the proof. Other finite samples are checks.

Theorem 5 excludes eleven profiles in degree fifteen at gap six. The remaining 80 boundary profiles and 430 profiles in all are candidates. The hypotheses for this screen concern the 37 rows with singleton sum five, degree fifteen and residual degree eight. The 404 other input rows are carried forward. All row numbers in (51) are one-based within the group of 37.

The tests depend on the mathematical hypotheses identified in the paper. Replaying earlier archives is separate from proving inherited results. Independent peer review and a comprehensive novelty comparison remain outstanding.

## Changes since research draft 01

All five theorem statements retain their mathematical conclusions. All 59 numbered displays and the three TSV outputs are unchanged. The source and proof now specify the quotient in Theorem 1, the effect of removing localization and the recurrence implication that puts every entry of H in J. The two lowest generator counts give a lower bound independently of higher weights.

The example on page 10 gives both normalized endpoint polynomials. Its determinant is −2/15. The correction affects only the evaluation, since (28) was already correct. In (45) the sum of weights equals one. We give the diagonal derivative at e = 5, the recurrence for (48) and the only coprime root in (50), which gives q = 1.

On page 18 row 11 admits either the triangle 235 or the two doubled edges 23 and 45. They cannot occur together, since only two copies of 23 are available. Row 12 has two triangles sharing the single edge 45. The proof in row 37 uses only the upper bound p_5 ≤ −35/2. The row indices agree with the row15 field of excluded186.tsv. The command on page 20 occupies its own line.

## Replay

Extract the ZIP into an empty directory. Use a trusted Python environment with assertions enabled. Tested with Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6. With RLIMIT_AS available, limit.py caps the address space of each process at 27,500,000,000 bytes. Replay runs at most two checks at once and requires no network connection.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.186_distribution.zip
~~~

Both commands check the manifest and reproduce fourteen logs. The second also compares all files with the ZIP. SHA256SUMS.txt lists 41 files, excluding itself. There are 42 files in total. Keep local builds outside the tree. Each script runs as python -B code/NAME.py with expected standard output in results/NAME.log.

| Script | Method |
| --- | --- |
| quotient186 | Adapts the coefficient recursion and sparse elimination of direct185.py. Use nonpivot monomials for the unknown coefficients in the original quotient. The minimum inputs are the union of the triples from the two v3.185 logs with q+k+1+min(eA,mB) at most 28. The monic denominators of [1, (5)] and its reverse allow truncation at min(eA,mB) for arbitrary multipliers. The three weights k-1,k,k+1 give 207 dimension triples. For (30) use only the first negative coefficient in weight three, for every 5 <= e <= 12 and e < m < q <= 24 with q a gap. The 671 tests are over the rationals. |
| cross186 | Separately compares the dimensions of the presentation and the two moment ranks in weights through k-1,k,k+1 for all 294 entries of moments185.log with k <= 8. Use normalized power sums, equivalently rescale the variables of (6) by a nonzero constant per part. The auxiliary value XY = -1 is off every cell. The cumulative losses at the gap are 0,1,3 or 0,1,4. |
| exception186 | Verifies (27), the second coefficient and the cancellation in (28) with exact rational functions. |
| mixed186 | Checks (45) and the mixed cubic coefficients symbolically. Tests (43) and (44) on every monomial of the required weight with positive j in the coprime mixed case for 5 <= e <= 17 and e < m <= 31 under q > m. Checks the resulting cubic rank in all 169 pairs. |
| pure186 | Computes the ten determinants by removing the smallest part in (40) with integer polynomial arithmetic. Extracts integer roots at least five. |
| checkpure186 | Uses the same moment identity, removes the largest part, handles all factors of the mean at once and changes the cubic columns by a unit triangular matrix. Tests integers directly up to a shift beyond which all translated coefficients have one strict sign. Compares all 445 coefficients. |
| boundary186 | Recomputes split and edge counts for 441 profiles and enumerates necessary blocks using multiplicities. Rebuilds the three TSV files on request. |
| cubic186 | Verifies the transformation laws and pole coefficients in (56) and (57) with SymPy. Uses vertex degrees and subsets of labelled edge copies to recheck the exclusion list and all output rows. Both enumerations share the geometric lemmas. |
| extra186 | Works over Q. For (4,6,2) apply the one- and two-variable Dunkl operators to reconstruct both polynomials, divide in the quotient, check that they clear the power and evaluate the determinant. For all 27 coprime cases with 2 <= e <= 4, e < m <= 7 and 0 <= r <= 9, compare (17) with the full Hankel kernel using a Gröbner basis, binomial series and the moment operator (5). |
| kernels186 | Reconstructs the two kernels in the free power-sum basis from elementary symmetric functions. Applies the full second-order operator as in weight185.py. Checks annihilation and ranks for the same 294 triples at three cutoffs and two parameters. Also tests XY = −1 in 11 noncoprime truncations with both kernels nonzero. The extra pairs are (4,6), (6,8), (6,9), (4,8), (3,6), from m+1 through 10,10,10,10,8 respectively. The additional trials concern Lemma 2 alone. |
| pairing186 | Calculates (48) in the coefficients of D(z), without using the moment recursion. Four examples check graded dimensions, 92 complementary pairing ranks and 4159 instances of (39). |
| specialize186 | Checks the partial derivatives in Lemma 3 for (5,10,11), (6,8,9), (6,9,10), including the boundary a = 1. Tests (36) by multiplying translated factors and expanding the full power for (6,8,10) and (9,12,15), with shifts 1, −1 and optionally 0. Checks the additional factor in (45) for arbitrary weights. |
| graphcheck186 | Reconstructs all 37 residual graphs by split masks. Enumerates all possible subgraphs and their simultaneous use under the edge capacities. H2345 means doubled edges 23 and 45, and T235 means a triangle on 235. The three graph checks use the same local geometric rules. |
| documents | Checks the English and Japanese numbered displays, metadata, inputs, tables, log counts, page layout, DOI and ORCID links and file hashes. It also checks the revised example, the two row arguments and the row 37 bound against the source and rendered text. |

To regenerate all three tables into a separate directory run

~~~sh
python -B code/boundary186.py --out ../regenerated
~~~

Compare gap186.tsv (430 rows), boundary186.tsv (80 rows) and excluded186.tsv (11 rows) against results. The inherited status field is historical. Use the E column to identify the new boundary. The two-letter edge names are unordered pairs of labels. The profile order is 1,2,3,4,5,12,13,14,15,23,24,25,34,35,45.

The sample calculations test consequences of the proofs. They do not rederive every inherited lemma or prove a general statement by sampling. For a short check of the two principal corrections run

~~~sh
python -B code/extra186.py
python -B code/graphcheck186.py
~~~

## Inputs

The three data files and code/limit.py are byte copies from results and code of the first archive. The other references supply proof dependencies. The three cited archives were replayed separately (13, 12 and 12 checks respectively).

| Archive | SHA-256 |
| --- | --- |
| GST_v3.185_distribution.zip | 36157e735ff26b4ec989dc8714bed66dc19275b4a9a07700595a94af83ab2b42 |
| GST_v3.184_distribution.zip | d40eb8f4ee04ea5340c35f2fab814b0c8e2a54b3eafefae47150799dc3bb484d |
| GST_v3.183_distribution.zip | 958889bc50a39cfc0efdaf151d6c6a478bdb921fef006230e77f1658ae0919be |

## PDF build

Copy paper.tex into clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798588800, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run twice

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.186_EN paper.tex
~~~

Run either comparison below from the ZIP extraction. Both check all pages for identical extracted text, URI targets, link locations and RGB pixels at 100 and 200 dpi. The second also checks the original build hash. For binary reproducibility use pdfTeX 1.40.26 with matching packages and fonts. Other environments, including pdfTeX 1.40.25, can produce a different hash even if page contents match. The content comparison is available without --strict.

~~~sh
python -B code/documents.py ../A/GST_v3.186_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.186_EN.pdf ../B/GST_v3.186_EN.pdf
~~~

The standalone PDF and the PDF in this archive have identical bytes. For distribution verification use the stored copy digest in SHA256SUMS.txt. The original build digest is for --strict only. The stored PDF carries C2PA provenance metadata.

| PDF | SHA-256 |
| --- | --- |
| Original two-pass build | a6c1b4a4cdd729c9795217060f1b1084b72ec9a78a6d72adb376ba4a07aa301d |
| Stored copy | de91d0cd37abcda8600adeefe61b226e6f9621737a78039bdd7f44c864eb6f89 |
