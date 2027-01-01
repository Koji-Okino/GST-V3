# Prior work, source checks and scope of attribution

Date: 2026-12-12

The graph interpretation and the 140-cell family are inherited from GST
v3.0--v3.11. Seven source/data files were copied from the actual v3.11 final
ZIP; SOURCES.csv identifies that archive and every member. The 21 single-
exception tables are directly rechecked in this version, rather than relying
only on the preceding paper's summary.

New conclusions are the exact 37/38 minimum cardinalities, the explicit
attaining core, compatibility of the 21 mandatory conditions, seven-bit
stabilization and the bijection between the two classes of inclusion-minimal
obstructions. The certificates prove both sides of the global minimum.

General minimal-unsatisfiable-subset and correction-set methods are prior
work. The bibliography cites Bailey and Stuckey (2005) for hitting-set
relationships in constraint systems, Wetzler, Heule and Hunt (2014) for RUP/
clausal proof checking, and Ignatiev, Morgado and Marques-Silva (2018) for
PySAT. No novelty or priority claim is made for these methods.

## Material consulted during preparation

- Bailey/Stuckey institutional publication record and abstract, including
  bibliography and hitting-set description:
  https://research.monash.edu/en/publications/discovery-of-minimal-unsatisfiable-subsets-of-constraints-using-h/
  Attempts to open the authors' old PDF URLs returned an iframe page; those
  attempts are not represented as a successful complete-paper read.
- Bendik/Cerna, MUST (2020), primary chapter PDF; definitions of critical
  constraints and inclusion minimality, pp. 137--138. Consulted as background;
  its enumeration tool is not used in this package.
  https://link.springer.com/content/pdf/10.1007/978-3-030-45190-5_8.pdf
- Wetzler/Heule/Hunt, primary author PDF, RUP definition and clausal proofs:
  https://www.cs.cmu.edu/~mheule/publications/drat-trim.pdf
- Ignatiev/Morgado/Marques-Silva, primary author preprint and official citation:
  https://alexeyignatiev.github.io/assets/pdf/imms-sat18-preprint.pdf
  https://pysathq.github.io/citation/

The custom JSON format is a restricted hinted RUP proof, not a claim of full
LRAT or DRAT-format support. The verifier uses only earlier unit/conflicting
clauses. DRAT-trim itself was not used. Discovery used PySAT 1.9.dev27 and its
CaDiCaL 1.9.5 backend; the delivered checks use neither solver.

Literature attribution and executable checks are preparation-side work, not
independent scientific verification. No broader literature-wide priority
claim is made. All cited external DOI URLs appear in full in ZENODO.md.

## Final bibliographic check

Reference 13 appears on pages 174--186 in Lecture Notes in Computer Science
3350 (PADL 2005). The Springer contents, Monash publication entry above and
University of Melbourne publication list agree.

- https://link.springer.com/book/10.1007/b105205
- https://cis.unimelb.edu.au/research/artificial-intelligence/research/agentlab/publications

The records for references 14 and 15 confirm pages 422--429 in LNCS 8561
and 428--437 in LNCS 10929, respectively. The PySAT citation above also
confirms the DOI and pagination for reference 15.

- https://www.scienceopen.com/book?vid=09fb8b1f-1839-49cb-bb6b-56e955bc7af8
- https://researchportal.ulisboa.pt/en/publications/pysat-a-python-toolkit-for-prototyping-with-sat-oracles/

These are bibliographic checks. The bibliography in ZENODO.md preserves
the 15 entries of the reviewed version.
