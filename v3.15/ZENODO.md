# Zenodo registration

## Title

Generative Structural Theory v3.15 — 2,288,053,248 Reduced Minimum Witness Covers for Optimal Prefix Reads

## Creator

Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date

2026-12-13

## Version

v3.15

## DOI

10.5281/zenodo.25107704

## Description

How many reduced minimum witness covers are there for optimal checkpoint reads? For the separated GST family on rings of 155 and 156 columns at storage times 62 and 63, this study considers 140 distinct nonsingleton decoder cells on a layer of 45 saved states. Each compatible query must be solved by one record in the cover.

The violation set of a record consists of the cells where it needs more than the optimal prefix length. A cover is reduced if no record can be replaced by one whose violation set is a proper subset. We count unordered families of violation sets, identifying label assignments that give the same sets.

There are exactly 2,288,053,248 reduced minimum profiles in each regime. The covers use 66 records for queries of at most 38 cells at arbitrary finite length or any fixed length of at least seven bits. They use 65 records for queries of at most 37 cells at six bits. Removing one forced violation set gives a bijection between the two classes.

Local constraints leave 1,241,210,880,000 candidates. On this candidate family, the smallest fixed set of compatible queries that decides coverage has size 23. Among all minimum covers, the least total number of violations is 216 or 215, respectively. Exactly 49,152 profiles attain the minimum in each regime.

If retaining original records takes priority, a minimum cover can keep 65 of the 72 records from v3.13, or 64 of the 71 eligible at six bits. The retained subset is unique in each case. One additional record suffices. Three independent binary choices give the eight possible violation sets of minimum size for this record.

The archive provides explicit labels, indexed access to every reduced minimum profile and two new proof certificates. Two dynamic programs and an inclusion–exclusion calculation agree. Graph checks confirm 65,053,380 hidden-layer recoveries and 6,886,768 optimal prefix reads. The graph interpretation uses earlier GST structural classifications. The enumeration leaves open the number of unreduced profiles and the number of distinct label assignments. Independent scientific verification remains open.

## Keywords

Checkpoint compression; Prefix codes; Set cover; Hitting set; Exact enumeration; Proof certificate

## References

1. Okino, K. (2026). Generative Structural Theory v3.9 — A Sharp Ring Threshold and the Cost of Optimal Short Reads. SD Lab LLC. DOI 10.5281/zenodo.25073559
2. Okino, K. (2026). Generative Structural Theory v3.11 — All Single-Exception Locations: Twenty at Six Bits, One More at Seven. SD Lab LLC. DOI 10.5281/zenodo.25093159
3. Okino, K. (2026). Generative Structural Theory v3.13 — All 204 Smallest Prefix Obstructions and Their Exchange Distances. SD Lab LLC. DOI 10.5281/zenodo.25093216
4. Okino, K. (2026). Generative Structural Theory v3.14 — Minimum Witness Covers for Optimal Prefix Reads. SD Lab LLC. DOI 10.5281/zenodo.25093453
5. Bailey, J., & Stuckey, P. J. (2005). Discovery of Minimal Unsatisfiable Subsets of Constraints Using Hitting Set Dualization. Practical Aspects of Declarative Languages, LNCS 3350, 174–186. [https://doi.org/10.1007/978-3-540-30557-6_14](https://doi.org/10.1007/978-3-540-30557-6_14)
6. Wetzler, N., Heule, M. J. H., & Hunt, W. A., Jr. (2014). DRAT-trim: Efficient Checking and Trimming Using Expressive Clausal Proofs. Theory and Applications of Satisfiability Testing – SAT 2014, LNCS 8561, 422–429. [https://doi.org/10.1007/978-3-319-09284-3_31](https://doi.org/10.1007/978-3-319-09284-3_31)
7. Ignatiev, A., Morgado, A., & Marques-Silva, J. (2018). PySAT: A Python Toolkit for Prototyping with SAT Oracles. Theory and Applications of Satisfiability Testing – SAT 2018, LNCS 10929, 428–437. [https://doi.org/10.1007/978-3-319-94144-8_26](https://doi.org/10.1007/978-3-319-94144-8_26)
