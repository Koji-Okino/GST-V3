# Sources and their roles

The numbers refer to the six entries in the paper and ZENODO.md.

1. GST v3.9 gives the threshold setting, finite layer and structural
   interpretation of the obstruction.
2. GST v3.11 gives the single-exception classification. Here the first
   21 records are checked directly, including the record whose only
   violation is the whole-layer cell.
3. GST v3.13 supplies the two lists of 204 minimum-size obstructions,
   their correspondence via cell 139, and the 72 records. The current
   work rechecks completeness as well as incompatibility. SOURCES.csv
   identifies the files from which the data were taken.
4. Bailey and Stuckey give background on hitting-set duality. The
   finite cover test uses the intersection of a query with the violation
   set of every record, followed by exhaustive enumeration.
5. Wetzler, Heule and Hunt provide context for clausal proof checking.
   The archive checks a restricted hinted reverse-unit-propagation trace.
   It does not require an external DRAT reader.
6. Ignatiev, Morgado and Marques-Silva describe PySAT, used with CaDiCaL
   for discovery and optional regeneration and with Glucose for the
   optional direct-bit experiment.

The main verification requires neither solver. The references describe
the inherited model, prior results and methods. They do not establish
the new lower bounds. The claims here concern only the specified layer,
cell convention, length regimes and query sizes.
