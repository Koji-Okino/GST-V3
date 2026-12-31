# Certificate format and verification contract

`data/closure.zlib` is a zlib stream. Decompression gives exactly 4,057,772 bytes. All multibyte integers below are unsigned little-endian. A complete read must end at the last byte.

1. Eight literal bytes `F3.30C01`.
2. A 16-bit count, 20.
3. For each case in `graphs.UNIVERSAL` order (endpoints 443, 479, 489, 497; ascending p within each): five 16-bit integers `v,p,q,number_of_local_paths,H`.
4. For every local path x, in lexicographic path-index order: a 16-bit number of labels.
5. For each label: an 8-bit substitution cost, then `(H+1)*(height(x)+1)` 8-bit crossing entries in row-major order. The row index is an initial cut of p; the column index is a current cut of x. Zero and end cuts are included.

There are 45,050 labels in total. At each of the twenty designated q there are exactly eight terminal labels. Label ordering is deterministic for reproducibility but the closure lemma does not require an ordering.

`graphs.export` independently reconstructs the model from the inherited vertex and rule tables. Its text stream starts with the number of cases. Each case has `v,n,number_of_directed_edges,p,q`, n heights, then directed edge records `x,y,a,b,c,row,digit`. An edge replaces old steps between cuts a and b with new steps ending at c. A negative row denotes a single-option rule. Reverse edges are checked. Selecting fixed digits is also compared with direct substitution construction for both test systems.

The verifier checks that the initial list has a label no larger than cost zero with entries `abs(i-j)`. For every label at x and every union edge x→y, it computes the legal-image crossing update and finds a label at y with no greater cost or entries. These are 225,532 closure checks. Entrywise monotonicity proves by induction that an endpoint label lower-bounds every arbitrarily long walk. No cap on walk length is used by the proof.

The generator searches by nondominance and keeps witnesses. It can use different options of one rule row on different edges. Such witnesses are union-graph walks and need not be legal in a fixed system. The verifier does not assume the generator is correct. The terminal check verifies every witness matrix and consistency flag, and specifically checks that terminal labels 1 and 2 in all twenty cases are realized in the single system `626=1,725=1,756=2`, all other digits zero.

All 160 witness walks are in `terminal_walks.json`. Every record gives its cost, path-index walk, crossing matrix and `coherent` flag. An inconsistent walk is never used as a fixed-system upper bound.

The terminal inequalities apply only to supported marks, nonnegative multiplicities and total 41. Coefficient checks reduce all terminal excesses to nonnegative combinations of the two slacks. They are combined with the common single-option walk and the inherited global exclusions from v3.29. A zero-filled or otherwise weakened bogus certificate might satisfy some closure conditions but would fail the terminal proof checks; both verifiers must be run.
