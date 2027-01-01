# How the finite witnesses were found

## Upper bounds

The first step was to look for a query served by only one of the original 72 records. This exposed 67 indispensable indices in that collection. Removing the other five and recomputing the hitting sets established that all five could be removed together.

The next search generated additional records by retaining cells already satisfied and trying to satisfy more cells simultaneously. It combined candidate violation sets, examined small hitting sets left uncovered and used the extra queries to guide replacements. In particular the search replaced a group of four records associated with cell 62 by a group of three and strengthened other records. A tentative 65-record construction left 1,020 candidate sets at the target size, including 816 beyond the desired 204. That failure only rejected the trial collection. The final 66-record construction uses 57 unchanged labels from the original collection and nine other records.

## Lower bounds

Exploration projected violation sets onto the variable cells together with extra cells including 5, 6, 19, 46 and 63. Smaller candidate lists were tested for whether their queries could share a record. The resulting 29 probes are explicit finite objects in the archive. The partition into singleton groups and two triples permits a direct lower bound without relying on an optimization status. The two complements of H and the two enlarged unions are necessary parts of the argument in the paper.

Exploratory formulas, preliminary traces, trial banks and temporary scripts are outside this distribution. A temporary statistics calculation attempted to hash a mutable set. It was corrected to use immutable keys and rerun. No claim uses the failed calculation, a trial timeout or a solver status as evidence. The supplied programs reproduce the mathematical checks on the exhibited objects and can regenerate the final proof. They do not replay the full search history.

## Final checks

The source comparison uses the v3.13 release ZIP. The first 21 records consist of the 20 six-bit single exceptions, followed by the seven-bit exception at cell 139. Pair repairs, the earlier minimum-core witnesses and the nine v3.13 additions complete the 72 records in the earlier order. See SOURCES.csv and check_source.py.

The four main checks were run sequentially with 30 monitored files unchanged. Resource figures in run_summary.json describe the individual Linux child processes of those four commands. They are not measurements of the whole search. Later documentation and readable CSV indices are outside the monitored set. The distribution manifest covers those items as well.

The primary verifier reconstructs the formula. The generator constructs it with a separate routine, runs CaDiCaL through PySAT, converts a raw trace and checks the resulting hinted proof. Regeneration with the recorded environment produced the same proof bytes. The second replay specializes each row using a common trace. It has shared assumptions, as do both hitting-set checks. None of these tests is an external replication.
