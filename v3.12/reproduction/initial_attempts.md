# Preliminary attempts and evidence boundaries

These are preparation-side development records, not independent verification.
Successful default verification is recorded separately in run_summary.json.

## Search and proof exploration

The initial SAT probe found a six-bit labeling of the 21 mandatory cells and
refuted the full family. Ten deterministic deletion orders produced inclusion-
minimal candidates of sizes 43,44,42,44,43,43,43,41,44,47. These candidates
were not treated as minimum-cardinality results. Their original exploratory
scripts and lists are retained under discovery/history/.

An exploratory scan of 7,021 optional-cell pairs found 17 compatible deletions.
Only those 17 positive tables are used in the delivered mathematical proof;
no complete pair classification is claimed from solver statuses.

The implicit hitting-set search then added 25 correction witnesses and found
an incompatible 38-cell candidate. The final lower-bound certificate is a
separate 575-node exhaustive proof, not the optimizer's return status.

A Glucose proof for an earlier 41-cell candidate was generated. Its Python
hint-building run was stopped by the operator (exit 130) after 19,000 additions
had been reported, because the 38-cell result superseded that candidate.
No conclusion relies on that stopped conversion.

A Python hint conversion for the 38-cell CaDiCaL proof was also stopped by the
operator (exit 130) after 26,000 additions had been reported; a faster C++
converter was used instead. That first C++ conversion checked 197,026 RUP
additions and retained 146,723 lemmas, but kept unnecessary propagation hints.
Its JSON was 1,947,240,161 bytes. An attempt to load that JSON in Python ended
with exit 137 and a Killed message before a verification result. The exact
termination cause was not established. Its identity is retained in
oversized_attempt_identity.json; the oversized file is not distributed.

The converter was revised to retain only propagation reasons needed for each
conflict and then only dependencies needed for the final empty clause.
The final conversion again checked all 197,026 additions, retaining 136,647
lemmas and 6,049,905 hints in 49,010,738 bytes. A separate Python verifier
checked the entire delivered trace. The final converter source is retained;
its earlier C++ source was not separately snapshotted. No reconstructed
source is represented as an original source snapshot.

## Table generator

The first make_tables.py source had a raw-string trailing-backslash syntax
error in the metrics string. It stopped before generating output. That source
is retained as discovery/history/make_tables_attempt01.py. The corrected
source constructs the same intended TeX control strings using chr(92), and
all four table/metric files were then generated and checked successfully.

## Manuscript layout

The first seven-page typesetting pass reported one overfull line in the
long initial-attempt filename. A permitted line break was inserted. The
fixed-length theorem and general one-condition correspondence were then
added to the manuscript; their logical argument uses the already checked
witnesses and 38-cell refutation. Final typesetting and rendering are checked
separately; the early TeX log is retained as tex_initial.log.

## Record interpretation

Historical scripts preserve their original exploration-relative paths and
are not supported entry points. The runnable optional regeneration program
is discovery/rebuild_upper.py. The four default checks are the supported
verification route. No failed, stopped or killed process supplies a negative
mathematical proof, and no unmeasured peak memory is reported as measured.
