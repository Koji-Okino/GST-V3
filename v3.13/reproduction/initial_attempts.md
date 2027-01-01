# Earlier attempts and evidence boundaries

The original bit-variable scan began from 42 violation sets. Its first
three added six-bit records reduced 5,824 candidates to 560. A subsequent
search using prefix equalities took those first three tables as seeds.
It added six more tables and found 204 survivors. The bit-variable scan
also ran to completion, finding the same 204 with a different sequence of
nine tables. Both searches shared the inherited data. The additional
check in check_queries.py recomputes the alternative violation sets and
compares both lists as sets. Neither set of solver statuses proves
incompatibility. The combined RUP proof supplies that step.

The first equality experiment checked child splits through depth five
only. A model failed global injectivity at X, and the label assertion
rejected it. The first log is discovery/history/equal.log. The loop was
corrected to include depth six, giving 617 additional split clauses.
The corrected exploratory script and equal2.log are retained. The earlier
script was edited in place and was not separately snapshotted. The
supported rescan and the proof generator both include the sixth level.

A separate exploratory C++ search recursively split the v3.12 example.
It was stopped by the operator (exit 130) with no result once the joint
refutation and its check were available. The trial input and source are in
discovery/history/. A preliminary statistics attempt could not import
an optional graph library. The final exchange checks use standard Python
breadth-first search. No stopped or failed search supports a theorem.

A temporary script for assembling the optional rescan had a quoting syntax
error before writing the rescan. The initial four-command wrapper ran
while the optional script was being added. All four children exited zero
but the input-stability check correctly rejected the run. Its 32-file
inventory, four logs and summary are retained under attempt01/. The only
difference in the successful rerun's 33-file inventory is the addition of
discovery/rescan.py. No existing tracked file changed. The new run started
after the addition and all four before/after comparisons passed. The
transient assembly script was not preserved. The separately recorded
optional replay was also successful.

Peak RSS measurements apply to the four supported commands in the
measurement wrapper. They do not estimate whole-host, exploratory or
optional regeneration memory.
