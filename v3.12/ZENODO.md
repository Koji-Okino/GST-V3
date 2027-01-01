# Zenodo registration

## Title
Generative Structural Theory v3.12 — Smallest Prefix Obstructions: Thirty-Seven at Six Bits, Thirty-Eight at Seven

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.12

## DOI
10.5281/zenodo.25093195

## Description
How many decoder cells are needed before no single checkpoint record can attain the optimal prefix length in every cell? For the separated GST family on rings of 155 and 156 columns at storage times 62 and 63, this study determines the smallest incompatible subfamilies among 140 distinct nonsingleton cells in a 45-state hidden layer.

The minimum is 37 cells at six bits and 38 at every fixed length of at least seven bits. It remains 38 when any finite length is allowed. Every family of at most 36 cells has a six-bit solution, and every family of at most 37 cells has a seven-bit solution.

Every obstruction that persists at all finite lengths contains the 21 indispensable conditions identified in v3.11. An explicit six-bit table satisfies these 21 conditions simultaneously. Adding 17 specified conditions gives a smallest 38-cell obstruction. The archive supplies a compatible labeling for each of the 38 possible one-condition deletions. Removing the whole-layer condition X leaves a 37-cell family that requires exactly seven bits.

Seven bits settle compatibility for every subfamily. Adjoining X gives a bijection from inclusion-minimal six-bit obstructions to inclusion-minimal arbitrary-length obstructions, increasing each cardinality by one. This also covers larger inclusion-minimal obstructions without enumerating them.

The lower bound uses 21 inherited single-exception witnesses and 42 further six-bit tables. A 575-node branch-and-packing certificate shows that hitting all 42 violation sets requires at least 17 conditions outside the indispensable 21. For the upper bound, X reduces the displayed 38-cell problem to a six-bit CNF with 11,160 variables and 46,626 clauses. A checked reverse-unit-propagation proof derives the empty clause using 136,647 lemmas and 6,049,905 clause hints. The four verification commands require no SAT or SMT solver. SAT is used only for discovery and optional proof regeneration.

Finite checks cover 102 table profiles, 14,280 cell reads and 179,520 table comparisons over 1,760 integer-horizon occurrences. Direct graph evolution covers both complete initial families, actual local histories and 39 tables fixed at storage. It yields 875,924 input/time comparisons and 17,259,060 hidden-layer recoveries. The archive includes the proofs, witnesses, verification programs, source identities and reproduction records.

The minimum counts distinct, unweighted cell conditions in one fixed-word hidden layer. The graph interpretation relies on prior GST structural classifications and applies to the stated rings and storage times. The study leaves open the enumeration of all smallest and all inclusion-minimal obstructions, the classification of all correction sets and the universal early-storage endpoint, which remains between 57 and 61. The supplied checks establish author-side reproducibility. Independent scientific verification remains open.

## Keywords
Checkpoint compression; Minimum unsatisfiable subset; Prefix obstruction; Hitting set; Proof certificate; Zero-error coding

## References
1. Okino, K. (2026). Generative Structural Theory v3.0 — Predicting Global States from Local Observations in a Rewiring Graph. SD Lab LLC. DOI 10.5281/zenodo.25053174
2. Okino, K. (2026). Generative Structural Theory v3.1 — Persistent Global Ambiguity under Local Observation. SD Lab LLC. DOI 10.5281/zenodo.25053238
3. Okino, K. (2026). Generative Structural Theory v3.2 — Recovering Local Observation Histories from a Global Snapshot. SD Lab LLC. DOI 10.5281/zenodo.25053272
4. Okino, K. (2026). Generative Structural Theory v3.3 — One Global Checkpoint for Recovering the Initial Graph. SD Lab LLC. DOI 10.5281/zenodo.25053307
5. Okino, K. (2026). Generative Structural Theory v3.4 — Optimal Compression of a Late Global Checkpoint. SD Lab LLC. DOI 10.5281/zenodo.25053332
6. Okino, K. (2026). Generative Structural Theory v3.5 — A Checkpoint Bitstream Optimal at Every Decoding Time. SD Lab LLC. DOI 10.5281/zenodo.25073491
7. Okino, K. (2026). Generative Structural Theory v3.6 — Decoder-Adaptive Reading of a Globally Optimal Checkpoint Record. SD Lab LLC. DOI 10.5281/zenodo.25073511
8. Okino, K. (2026). Generative Structural Theory v3.7 — A Prefix Obstruction to Simultaneously Optimal Checkpoint Reads. SD Lab LLC. DOI 10.5281/zenodo.25073527
9. Okino, K. (2026). Generative Structural Theory v3.8 — Two-History Compatibility for Optimal Checkpoint Reads. SD Lab LLC. DOI 10.5281/zenodo.25073539
10. Okino, K. (2026). Generative Structural Theory v3.9 — A Sharp Ring Threshold and the Cost of Optimal Short Reads. SD Lab LLC. DOI 10.5281/zenodo.25073559
11. Okino, K. (2026). Generative Structural Theory v3.10 — A Single Exceptional Cell at Six or Seven Bits. SD Lab LLC. DOI 10.5281/zenodo.25073586
12. Okino, K. (2026). Generative Structural Theory v3.11 — All Single-Exception Locations: Twenty at Six Bits, One More at Seven. SD Lab LLC. DOI 10.5281/zenodo.25093159
13. Bailey, J., & Stuckey, P. J. (2005). Discovery of Minimal Unsatisfiable Subsets of Constraints Using Hitting Set Dualization. Practical Aspects of Declarative Languages, LNCS 3350, 174–186. [https://doi.org/10.1007/978-3-540-30557-6_14](https://doi.org/10.1007/978-3-540-30557-6_14)
14. Wetzler, N., Heule, M. J. H., & Hunt, W. A., Jr. (2014). DRAT-trim: Efficient Checking and Trimming Using Expressive Clausal Proofs. Theory and Applications of Satisfiability Testing – SAT 2014, LNCS 8561, 422–429. [https://doi.org/10.1007/978-3-319-09284-3_31](https://doi.org/10.1007/978-3-319-09284-3_31)
15. Ignatiev, A., Morgado, A., & Marques-Silva, J. (2018). PySAT: A Python Toolkit for Prototyping with SAT Oracles. Theory and Applications of Satisfiability Testing – SAT 2018, LNCS 10929, 428–437. [https://doi.org/10.1007/978-3-319-94144-8_26](https://doi.org/10.1007/978-3-319-94144-8_26)
