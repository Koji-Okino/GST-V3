# Zenodo registration

## Title
Generative Structural Theory v3.14 — Minimum Witness Covers for Optimal Prefix Reads

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.14

## DOI
10.5281/zenodo.25093453

## Description
How many binary checkpoint records must be prepared in advance to cover every compatible query up to the first obstruction size? For the separated GST family on rings of 155 and 156 columns at storage times 62 and 63, this study considers 140 distinct nonsingleton cells on a fixed layer of 45 saved states. Each query specifies a set of cells. One record must attain the shortest possible prefix read in every cell of that query. The choice of record may vary between queries.

When any finite length is allowed, 66 records are necessary and sufficient for queries of at most 38 cells. The same minimum holds at every fixed length of at least seven bits. At six bits, the minimum is 65 records for queries of at most 37 cells. Restricting the choice to the 72 records from v3.13 raises the minima to 67 and 66, respectively. Within that collection the optimum is unique in each regime.

The lower bound of 66 uses a fixed set of 28 cells. At least 37 records must violate exactly one of these cells, and at least 29 must satisfy all 28. Among 29 test queries containing all 28 cells, the largest pairwise incompatible subfamily has size 25. Covering the 29 queries requires 27 records. Two triples explain the gap. Each pair within a triple admits a common record, but no record solves all three queries. One-cell extensions of two queries raise the requirement from 27 to 29.

For the narrower task of witnessing every single deletion from the 204 smallest obstructions, the exact minima are 40 and 39. Each of the two supplied collections contains exactly 128 minimum subcollections for this task in each regime.

The archive provides explicit labels, a query program and solver-free verification. A checked reverse-unit-propagation proof covers 615 tests involving 521 distinct families. Graph checks verify 29,207,640 hidden-layer recoveries. Violated cells may require longer reads. These results concern distinct cells in the specified layer. The graph interpretation uses earlier GST structural classifications. Independent scientific verification remains open.

## Keywords
Checkpoint compression; Prefix codes; Set cover; Hitting set; Incompatibility; Proof certificate

## References
1. Okino, K. (2026). Generative Structural Theory v3.9 — A Sharp Ring Threshold and the Cost of Optimal Short Reads. SD Lab LLC. DOI 10.5281/zenodo.25073559
2. Okino, K. (2026). Generative Structural Theory v3.11 — All Single-Exception Locations: Twenty at Six Bits, One More at Seven. SD Lab LLC. DOI 10.5281/zenodo.25093159
3. Okino, K. (2026). Generative Structural Theory v3.13 — All 204 Smallest Prefix Obstructions and Their Exchange Distances. SD Lab LLC. DOI 10.5281/zenodo.25093216
4. Bailey, J., & Stuckey, P. J. (2005). Discovery of Minimal Unsatisfiable Subsets of Constraints Using Hitting Set Dualization. Practical Aspects of Declarative Languages, LNCS 3350, 174–186. [https://doi.org/10.1007/978-3-540-30557-6_14](https://doi.org/10.1007/978-3-540-30557-6_14)
5. Wetzler, N., Heule, M. J. H., & Hunt, W. A., Jr. (2014). DRAT-trim: Efficient Checking and Trimming Using Expressive Clausal Proofs. Theory and Applications of Satisfiability Testing – SAT 2014, LNCS 8561, 422–429. [https://doi.org/10.1007/978-3-319-09284-3_31](https://doi.org/10.1007/978-3-319-09284-3_31)
6. Ignatiev, A., Morgado, A., & Marques-Silva, J. (2018). PySAT: A Python Toolkit for Prototyping with SAT Oracles. Theory and Applications of Satisfiability Testing – SAT 2018, LNCS 10929, 428–437. [https://doi.org/10.1007/978-3-319-94144-8_26](https://doi.org/10.1007/978-3-319-94144-8_26)
