# Sources and their roles

Numbers match the seven entries in the paper and ZENODO.md.

1. GST v3.9 supplies the finite layer and the ring and storage-time setting.
2. GST v3.11 classifies the possible single exceptions. The 21 singleton representatives are also checked by direct evaluation here.
3. GST v3.13 supplies the 204 smallest obstructions in each regime and the 72 original label records. Cell 139 relates the two catalogues.
4. GST v3.14 supplies the minimum sizes, the equality constraints, probe families, finite certificate and a reference cover. SOURCES.csv identifies all 30 inherited files. The supplied v3.14 checks replay the finite results used here.
5. Bailey and Stuckey provide background on hitting-set duality. In this problem, a query fails every record exactly when it hits every violation set.
6. Wetzler, Heule and Hunt describe clausal proof checking. The two new certificates use reverse unit propagation with explicit earlier-clause references.
7. Ignatiev, Morgado and Marques-Silva describe PySAT, which provides the interface for the discovery search and optional proof regeneration.

The new enumeration, the minimum test count and the retention calculation use the finite inputs and certificates documented in this release. The six main verification commands do not require a SAT solver.
