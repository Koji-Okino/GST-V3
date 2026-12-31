# Generative Structural Theory v3.98

**A Finite-to-One Projection to the Real Projective Line for Five Binary Forms of Degree Nine**

Preprint · 20 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25416775

## Identifying the distributed PDF

Use the first row when checking the standalone PDF or the copy in this archive. The second row identifies the output of both clean pdfLaTeX builds before storage. The bytes differ. Extracted text and 100 dpi RGB pixels agree on all 16 pages. The page hashes and build log hashes are in results/pdf_check.json.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| GST_v3.98_EN.pdf | 270,998 | bb7341f08eb7cc8a866e66a81b56ff24858a0ac2581f0ce7483aa723ed8eca87 |
| Clean builds A and B | 228,505 | 108f2cb37da4fc4eadc0e2a0ccb81af6119e55901a336b306eb6e815b84904ad |

## Scope

For five distinct real binary forms of degree nine, including zero and with gcd one, let v be the degree of the gcd of the ten triple Vandermonde products. Assume v > 18. The normalization and the five coordinates are from GST v3.96. The signs and order list are from GST v3.97.

1. Sections 2–5 prove that all normalized coefficients at each realization generate a field of transcendence degree at most one over the rationals. Equation (23) maps realizations to the real projective line with finite fibers. Its one fixed transcendental constant is part of the formula. Equations (26)–(27) give a separate finite procedure for choosing integer coefficients.
2. Section 6 uses a seminorm defined by an unmarked quadratic, including a real double root. Four exact certificates yield two pairs of bounds. Each pair contradicts a triangle inequality. Eight words are excluded, leaving 80 orders in 22 classes.

No nonempty fiber is asserted. The actual integer projection coefficients, the four elimination degrees and the realizability of the remaining orders are unknown here. The example with product bound 120 on page 12 concerns a separate test curve.

The English manuscript is GST_v3.98_EN.pdf. Its source is paper.tex. The Japanese proof is in PROOF_ja.md. Both sources contain the same 38 numbered displays. REVIEW.md identifies proof obligations. ZENODO.md contains the registration text.

## Reproduction

Run one command at a time in the extracted root with Python assertions enabled. On systems with RLIMIT_AS, code/limit.py limits each process to 27,500,000,000 bytes or a lower existing limit. On other systems apply the same bound externally. Archive checks and all mathematical tests can be run without a network connection.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/run.py

The runner compares eight logs, in sequence, against results/*.log. It uses SymPy. The optional search also uses NumPy and SciPy. In the recorded environment Python was 3.12.16, SymPy 1.14.0 and NumPy 2.3.5. The optional search used SciPy 1.17.0. The document checks used PyMuPDF 1.26.6. Exact rendering and typesetting hashes may depend on installed versions and fonts. The command-line examples use python3. On Windows the equivalent Python launcher can be used.

## Mathematical checks

- proof_checks.py checks the split assignments and residual degrees, the degrees and three simple zeros of the normalized ratios, the local order shift, the two determinant expansions, the two moment expansions, the logarithmic identities and the residue calculations including the change of chart.
- interpolation.py enumerates the factors in (13) from the two classes at each split. It checks the cancellations in (14)–(17), the degree drop in N − O and the sign contradiction given the endpoint signs verified separately by catalogue.py.
- projection.py checks (22) on an example with repeated and nonreal roots by comparing rational trace forms against root isolation. It checks the five-point interpolation matrix, all four choices in the separate curve example, and a homogeneous polynomial for which the two smallest choices fail.
- trace_check.py verifies the same 27 counts without reading projection.py or the stored logs. It builds the trace forms from Newton sums and computes their signatures from characteristic polynomials. Sturm counts on each gap give the reference values. Seven nonconstant cases give 153 signatures and 153 sign counts in total. The script also checks the all-constant branch.
- residual.py and second.py check the four archived certificates by two different implementations. catalogue.py reconstructs the order classes and the sign table. weight_tests.py tests perturbations in both verifiers.

The example on page 12 has three real roots among the seven roots of the squarefree part of PP′. The 27 counts are indexed by all sign triples. Three counts are one and 24 are zero. The two tails supply two more sign triples. Leading coefficients for the unrelated test curve in (26)–(27) are all one. The output of each method can be checked separately.

    python3 -B code/projection.py
    python3 -B code/trace_check.py

The algebra checks cover specific identities and examples. The proofs involving derivations, regular functions, residues over all points, elimination and finiteness are in the paper. The scripts do not construct the plane images for the actual GST set, enumerate the projective line or decide whether the set is empty.

## Input and output lists

The two text inputs are byte copies of the corresponding results from GST v3.97, DOI 10.5281/zenodo.25416757. The SHA-256 of GST_v3.97_distribution.zip used here is
232be68d3e5246b216e422500c78ddb79508e57640830581e0da734cd503abcc.
The two input digests are fixed in code/catalogue.py. The profile digits enumerate first the five singletons and then the ten pairs in lexicographic order. The ten residual degrees use that pair order.

| File in results | Contents |
|---|---|
| candidates.txt | Profile 110002122212122, residual degrees 2202022000 and remaining count |
| survivors.txt | The 80 surviving signed words with their profile |
| flow.tsv | Totals at entry and exit |
| excluded.tsv | All eight excluded rows with their representatives |
| orbits.tsv | Representatives, sizes, members and disposition for all 24 input classes |
| endpoints.tsv | Affine order and the quadratic factors negative at each of A, G, K, B for all 88 rows |
| certcheck.tsv | Counts per certificate including the second verifier's assignments |

The input rows of data/survivors.txt are numbered from one. All row references in the paper and tables refer to this file. The positions within a word start at zero. A dash in a sign column means that no quadratic is negative there. A chart starts just after M and is reversed if needed to put G before K. Uppercase letters in that column identify the factors independently of their signs.

    python3 -B code/catalogue.py
    python3 -B code/catalogue.py --export ../new-tables

Use a new directory for export. The first command compares the seven tables with the archived copies. For a cross-version check, run the export command in the GST v3.97 distribution with a different destination and compare its candidates.txt and survivors.txt with the inputs in this archive.

## Integer certificates

The following three commands use only the standard library. They verify the archived records, including all incidences, signs, orders and balances, and test changes to the records.

    python3 -B code/residual.py
    python3 -B code/second.py
    python3 -B code/weight_tests.py

Each line of data/residual.jsonl contains [row, profile, word, covered rows, V, E, T, C, cut]. V lists the five-vectors of the contrasts. Indices start at zero except for input rows. Start with the marks in word order and append the residual roots in contrast order, scanning by increasing terminal visible mark. Even when two roots could coincide, they have separate indices. Each last entry of a term of E or T is a signed or positive integer weight respectively. J and c specify the three contrast indices and coefficients of a dependence. Section 6 uses E for a smaller class in the definition of visibility. In the serialized record E is the list of equations.

- ["m",j,g,a] in E evaluates contrast j at visible mark g as in v3.96 (30).
- ["r",J,c,s,u,a] in E evaluates at root u of contrast J[s] after removing all common split factors. Take the log magnitude of the earlier remaining weighted term minus that of the later one in J. The selected arc has empty triple intersection with any pair of residual arcs from the other terms.
- ["h",j,S,a] in E is the two-root equality in v3.97 (34). Its coefficients include twice the scalar logarithm, a common amplitude for S, the values of S at invisible marks and residual roots, unordered resultants and the signed contribution from the squared contrast sum.
- [i,j,k,l,u,v,a] in T gives a four-point inequality for that cyclic order. The choices (1,0), (0,1), (1,1) select the two strict bounds and the weak sum bound of v3.96 (32).
- ["der",g,J,c,q,h,l,a] in T gives a derivative inequality. For l = −1 take L_q − L_h. Otherwise take 2L_q − L_h − L_l − 2. Here L is the log magnitude of the weighted contrast after removal of the split factor at the common simple zero g.
- [u,v,J,c] in C proves u precedes v in their common lift. The third contrast has no residual arc meeting the overlap. A tie is impossible after common-factor cancellation. A reverse order forces three equal signs in each possible gap, contradicting the dependence.

- [S,t,j,k,b,a] in cut gives the factor, the three mark positions, the integer b and the positive multiplier a of the extra weak hypothesis (31). Each pair of records interchanges j and k and keeps S and t fixed.

For row 11 the two bounds are 1/√2 and 1/4. For row 14 both are 1/2. The bounds are strict in every case. The sums of integer-weighted terms use 479 equations, 449 ordinary inequalities and four added hypotheses, counted with repetition across the four records. Of the ordinary inequalities 316 are strict and 133 are weak.

The second verifier is self-contained apart from the local resource limit. It counts prime exponents and factor multiplicities. For a quadruple it checks all assignments to marks or four ordered positions per gap, including possible ties. Comparisons restrict the order on a common lift. The test suite increments each of 932 weights separately and reverses each of 22 comparisons separately. Both verifiers must reject every one of these 954 changes and accept all four original records.

## Optional search and typesetting

    python3 -B code/find_residual.py ../new-records.jsonl
    python3 -B code/second.py data/survivors.txt ../new-records.jsonl

The search takes the two specified representative rows 11 and 14 and the four target bounds as input. It uses primitive contrasts with entries of magnitude at most two and residual degree at most five. It reads the input words without reading the archived certificates. Compare the new file with data/residual.jsonl and the search output with results/find_residual.log. A numerical optimizer proposes supports. Integer elimination recovers the weights and exact verification determines acceptance. Another optimizer version can choose different supports. Supply a fresh output filename.

    python3 -B code/documents.py
    python3 -B code/pdf_check.py
    python3 -B code/rebuild.py ../new-builds
    python3 -B code/pdf_check.py ../new-builds

The last two commands use a fresh directory and require pdfLaTeX with the packages and fonts used by paper.tex. Each of two clean builds runs two passes with a fixed timestamp. The original builds agree byte for byte. The recorded engine was pdfTeX 1.40.26 with LaTeX2e 2024-11-01 patch level 2. The distributed PDF is checked against the original builds using extracted text and 100 dpi RGB renderings on all 16 pages. The hashes in results/pdf_check.json distinguish the build output and distribution even when storage rewrites the PDF. The separate PDF is the same file as the one in this ZIP. Use results/pdf_check.json to check the individual page hashes.

SHA256SUMS.txt covers the other 44 files in this 45-file archive.
