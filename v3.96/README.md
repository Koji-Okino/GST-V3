# Generative Structural Theory v3.96

**Reconstructing Five Binary Forms of Degree Nine from Five Real Parameters**

Preprint · 20 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25416740

## What the two results establish

1. For the unique profile allowed by v3.95, a root and two monic quadratic factors determine at most one normalized labelled realization. Sections 1–4 give the reconstruction and a converse. The worked example passes both endpoint bounds and fails the first divisibility.
2. Sections 5–8 exclude 18 signed cyclic orders by five exact certificates. The 96 remaining orders form 26 classes. Their realizability and the existence of any admissible five-tuple are open.

Both arguments use GST v3.95. Theorem 1 uses its list of 114 orders for the sign check. Theorem 2 uses that list as input and derives the exclusions without applying the reconstruction test. The example in (18)–(22) excludes one tuple and contributes no order to the count.

## Reading the paper

- GST_v3.96_EN.pdf is the 12-page English paper. The source is paper.tex. PROOF_ja.md gives the Japanese proof with the same 41 numbered displays.
- REVIEW.md gives the proof checklist and explains how to verify the two types of cancellation. ZENODO.md contains the registration text.
- The data directory contains the two input lists and five certificates. The results directory contains seven output tables, computation logs, typesetting logs and page hashes. The code directory contains the reconstruction program, verifiers and reproduction tools.

## Reproduction

Run the commands from the extracted root. Use Python with assertions enabled. On systems with RLIMIT_AS, code/limit.py caps each process at 27,500,000,000 bytes or a lower existing soft limit. Run one job at a time. On platforms without RLIMIT_AS, apply the same ceiling externally. The numerical search is optional. The two certificate verifiers and the table checks use only the Python standard library.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/residual.py
    python3 -B code/second.py
    python3 -B code/catalogue.py
    python3 -B code/run.py

The last command checks the recorded outputs for symbolic identities, reconstruction controls, the example, two certificate verifiers, the catalogue and the changes to the certificates. It needs SymPy. The symbolic checks expand identities used in the proof. The unit, degree and uniqueness arguments are in the paper.

The recorded environment used Python 3.12.16 and SymPy 1.14.0. The optional search used NumPy 2.3.5 and SciPy 1.17.0. The document checks used PyMuPDF 1.26.6. The typesetting logs give the pdfTeX and package information.

## Inputs and seven output tables

The source for data/candidates.txt and data/survivors.txt is the results directory of GST v3.95, DOI 10.5281/zenodo.25384356. The source ZIP has SHA-256
8d6cc8cc3c5f70f29426ffbcf579e9e16d8022b5e1014dc13578da6fd6cb7552.
The two input digests are fixed in code/catalogue.py. The profile digits correspond to the five singletons followed by the ten lexicographically ordered pairs. The ten residual degrees follow the same pair order.

| File in results | Contents |
|---|---|
| candidates.txt | Profile, residual degrees and remaining count |
| survivors.txt | The 96 remaining signed words with their profile |
| flow.tsv | Input, excluded and remaining totals |
| excluded.tsv | The 18 excluded input rows and their representatives |
| orbits.tsv | Representatives and membership for all 31 classes |
| endpoints.tsv | Chart, order, factors negative at each test point and disposition for every input word |
| certcheck.tsv | Counts by certificate, including the second verifier's order assignments |

The endpoint table uses uppercase letters for split classes even when the original word has a lowercase mark. A dash in a sign column means that no quadratic is negative there. The word positions start at zero. Row numbers start at one and refer to the v3.95 survivors file throughout, including the output tables with row references. To regenerate the seven tables outside the archive, use a new directory.

    python3 -B code/catalogue.py --export ../new-tables

## Exact reconstruction from five rational inputs

Run the following from the extracted directory with assertions enabled. The program uses SymPy. Supply the five exact scalars a, i, i0, l, l0 in this order, where I = t² + i t + i0 and L = t² + l t + l0. Integers and fractions such as -3 and 2/5 are accepted.

    python3 -B code/reconstruct.py -1 -3 3 1 1

The program computes the positive square root in the rationals or a real quadratic extension, using the sign of W(a) A(1) I(1) / L(1) to choose the branch. It solves the four linear equations for the coefficients of N and O in descending order within each monic quadratic. The first two rows are the constant and linear terms modulo I, and the last two are the constant and linear terms modulo L.

The condition GK | AIO + BLN can be tested immediately after this solve. The example gives b = 2 and determinant 2880. It returns N = t² − 5t/9 + 1 and O = t² − 13t/9 + 13/9. The remainder 7/3 − 14t/3 rejects the tuple.

If the first check passes, the program reconstructs H and J by a polynomial Bézout identity, interpolates F and checks the other five divisibilities. All split factors must be pairwise coprime. For an accepted tuple it also verifies the five forms directly, including the same-side differences at each split and the gcd of all ten triple products. At infinity it uses 27 minus the maximum affine degree of those products. Homogenize the returned forms to degree nine.

    python3 -B code/reconstruct.py

With no arguments the program runs synthetic controls. These include an invalid endpoint, a nonpositive radicand and the worked example. Further tests use a repeated root of I over the rationals and over the field generated by the positive square root of 2. They check the linear system by a value and a derivative at the repeated root and compare the Bézout identity with six direct coefficient equations. They make no claim about existence or nonexistence for the remaining catalogue.

## Determinant records for residual roots

Run these commands from the unpacked root with Python assertions enabled.

    python3 -B code/residual.py
    python3 -B code/find_residual.py ../residual_new.jsonl

The second command is optional and requires NumPy and SciPy. Use a fresh path. The search uses coefficients in {-1,0,1}, residual degree at most three and three-term dependences computed from the first nonzero two-column minors. It includes derivative inequalities for rows 4, 6, 21 and 28. Rows 4 and 6 also use strict comparisons. The optimizer selects a support, after which integer elimination gives the exact weights. The search does not read the archived certificate. Different solver versions may give other valid weights.

Each array in data/residual.jsonl begins with [row, profile, word, covered rows, V, E, T]. Rows 4 and 6 append an eighth field C. Input rows count from one. Other indices count from zero. V lists the five-vectors of the contrasts. Start with the marks in word order and append the residual roots in contrast order, scanning each contrast by increasing final visible mark. Even when roots might coincide, they have their own indices.

The final entry of each term is an integer weight. Weights for E may have either sign. Weights for T are positive. Use base-two logarithms throughout. In a three-term dependence, J lists contrast indices and c lists their signed coefficients.

- An E entry ["m",j,g,a] uses the mark equality of equation (30) for contrast j at visible mark g.
- An E entry ["r",J,c,s,u,a] uses the residual root u of contrast J[s]. Remove the entire product of split factors invisible to all three contrasts. If i < j are the two positions other than s, take the logarithm of the absolute reduced c[i] term minus the corresponding logarithm of the c[j] term. The checker tests empty triple intersection with u's open arc for each choice of one residual arc in each of the other two contrasts. It uses one slot per mark and one per open gap.
- A T entry [i,j,k,l,u,v,a] uses the four points in the given cyclic order. The three choices (1,0), (0,1), (1,1) select the two strict bounds and the weak sum bound in equation (32), respectively.
- A T entry ["der",g,J,c,q,h,l,a] uses a simple zero at mark g of each of the three contrasts. For position t write L_t for the logarithm of the absolute value of c[t] times the contrast J[t] divided by the entire split factor of g and evaluated at g. This differs from the corresponding derivative logarithm by a common additive constant. If l equals −1 the test uses L_q − L_h. Otherwise it uses 2L_q − L_h − L_l − 2.

A C entry [u,v,J,c] proves a strict comparison of residual roots u and v from two of the three contrasts in the dependence. Write their forward arcs as (a,b) and (d,e), lifting indices so a ≤ d < b ≤ e < a + n, with n the word length. The third contrast has no residual arc meeting (d,b). After cancelling the common split factors as in the residual equations, a tie is impossible. To rule out reverse order, put a generic point between v and u. In each open mark gap of (d,b), all three weighted signs agree under that assumption. Recover each sign backwards from the next visible mark, accounting for the half-turn, intervening invisible marks and any intervening residual root. Only u is crossed among the residual roots. The resulting strict order allows the two consecutive points u,v to be represented by their containing arc (a,e) in the four-point test.

All weighted sums vanish as integer coefficient arrays, including their constants. Every sum contains at least one strict term.

## Checking the search and the documents

The second verifier reconstructs the quotients from signs in an affine chart. It enumerates weak orders with up to four slots per open gap, treating marks separately. It compares exponents of positive quantities. It can also read a newly searched file.

    python3 -B code/second.py data/survivors.txt ../residual_new.jsonl
    python3 -B code/weight_tests.py

The test increments each of the 1,029 weights separately and reverses each of the 17 strict comparisons separately. Both verifiers must reject all 1,046 changes and accept the original records. The tests examine these specific changes only.

    python3 -B code/documents.py
    python3 -B code/pdf_check.py
    python3 -B code/rebuild.py ../new-builds
    python3 -B code/pdf_check.py ../new-builds

The optional builds need pdfLaTeX with the packages in paper.tex. Use an unused directory. The two clean builds make two passes each with a fixed timestamp. The distributed PDF and the two identical typeset files have different byte counts. The extracted text and rendered pixels agree on every page. The hashes in results/pdf_check.json distinguish them, and give per-page text and 100 dpi RGB hashes. The final command checks both builds against the archived build digest and compares every page with the distributed PDF. Exact reproduction of bytes and rendered pixels can depend on the TeX installation, fonts and renderer versions.

SHA256SUMS.txt covers every other file in this distribution. The PDF in this archive is the same file as the separate English PDF.
