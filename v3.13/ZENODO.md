# Zenodo registration

## Title
Generative Structural Theory v3.13 — All 204 Smallest Prefix Obstructions and Their Exchange Distances

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.13

## DOI
10.5281/zenodo.25093216

## Description
Which smallest collections of decoder cells prevent a single checkpoint record from attaining every optimal prefix length? For the separated GST family on rings of 155 and 156 columns at storage times 62 and 63, this study classifies all such collections among 140 distinct nonsingleton cells of a 45-state hidden layer.

At six bits, exactly 204 obstructions attain the minimum size of 37 cells. At every fixed length of at least seven bits, and when any finite length is allowed, exactly 204 attain the minimum size of 38. Adding the whole-layer cell X pairs the two lists. The 38-cell families share 30 cells. Of these, 21 occur in every obstruction at arbitrary finite length. Each of the other nine can be absent from a larger obstruction.

Explicit choice rules generate the complete catalogue. Replacing one cell per move while remaining on the list gives two connected components of sizes 168 and 36, with diameters seven and five. Allowing up to two replacements per move connects the components through 72 edges and gives diameter four. For every integer r ≥ 2, the shortest distance from S to T is the number of cells in S but absent from T, divided by r and rounded up. The diameter is 7 divided by r and rounded up.

Forty-two inherited violation sets leave 5,824 candidate extensions. Nine additional six-bit records exclude 5,620 of them. A single formula tests whether any of the remaining 204 candidates is compatible. A reverse-unit-propagation proof refutes the formula with 35,500 lemmas and 1,963,942 clause hints. A second checker replays the same proof with each candidate fixed separately.

A collection of 72 records decides all families of at most 38 cells at arbitrary finite length. Its 71 six-bit records decide all families of at most 37 cells at six bits. The archive includes both lists, witnesses for all 7,752 single-cell deletions from the 38-cell list and solver-free verification programs. Direct graph checks give 31,862,880 hidden-layer recoveries.

The count concerns distinct, unweighted cells in one fixed-word layer. The graph interpretation relies on earlier GST structural classifications. The classification of larger inclusion-minimal obstructions and the minimum number of records needed for coverage remain open. The checks are author-side reproducibility work. Independent scientific verification remains open.

## Keywords
Checkpoint compression; Minimum unsatisfiable subset; Prefix obstruction; Hitting set; Reconfiguration; Proof certificate

## References
1. Okino, K. (2026). Generative Structural Theory v3.9 — A Sharp Ring Threshold and the Cost of Optimal Short Reads. SD Lab LLC. DOI 10.5281/zenodo.25073559
2. Okino, K. (2026). Generative Structural Theory v3.11 — All Single-Exception Locations: Twenty at Six Bits, One More at Seven. SD Lab LLC. DOI 10.5281/zenodo.25093159
3. Okino, K. (2026). Generative Structural Theory v3.12 — Smallest Prefix Obstructions: Thirty-Seven at Six Bits, Thirty-Eight at Seven. SD Lab LLC. DOI 10.5281/zenodo.25093195
4. Bailey, J., & Stuckey, P. J. (2005). Discovery of Minimal Unsatisfiable Subsets of Constraints Using Hitting Set Dualization. Practical Aspects of Declarative Languages, LNCS 3350, 174–186. [https://doi.org/10.1007/978-3-540-30557-6_14](https://doi.org/10.1007/978-3-540-30557-6_14)
5. Wetzler, N., Heule, M. J. H., & Hunt, W. A., Jr. (2014). DRAT-trim: Efficient Checking and Trimming Using Expressive Clausal Proofs. Theory and Applications of Satisfiability Testing – SAT 2014, LNCS 8561, 422–429. [https://doi.org/10.1007/978-3-319-09284-3_31](https://doi.org/10.1007/978-3-319-09284-3_31)
6. Ignatiev, A., Morgado, A., & Marques-Silva, J. (2018). PySAT: A Python Toolkit for Prototyping with SAT Oracles. Theory and Applications of Satisfiability Testing – SAT 2018, LNCS 10929, 428–437. [https://doi.org/10.1007/978-3-319-94144-8_26](https://doi.org/10.1007/978-3-319-94144-8_26)
