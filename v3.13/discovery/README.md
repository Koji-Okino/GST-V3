# Optional discovery

Use Python 3.12.16, python-sat 1.9.dev27 (CaDiCaL 1.9.5), Linux/WSL and
a C++17 compiler named g++. Run from the package root. Use new directories.

    python -B discovery/rescan.py scan_output
    python -B discovery/generate.py proof_output

The optional rescan takes the first three explicit additional tables as
seeds. They were found in the historical six-bit search. It uses prefix
equalities to find the other six tables and rediscover the surviving
extensions. Alternative solver builds may return different models.
The recorded replay gave the same nine tables and the same survivors.

The second command rebuilds the disjunctive CNF, solves it with proof logging,
compiles the retained C++ converter and checks the resulting proof with the
separate Python verifier. Its outputs are confined to the specified fresh
directory. The recorded replay reproduced the delivered proof byte for byte.
Proof bytes may depend on compiler and solver versions. The verifier checks
correctness without requiring a solver.

The original history files retain their exploration-relative paths, including
release/ and explor/. They are records only. The first three rows of
history/ws.json seeded the final search. The rest of that file belongs to
an alternative search. history/uns.json is in search order. The authoritative
list for verification is evidence/extensions.json, in lexicographic order.
The exploratory code is unused by the four standard checks. See the attempt
record for limits and the distinction between the two equality runs.
