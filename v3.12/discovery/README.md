# Optional discovery and proof regeneration

The four root-level verification commands need no SAT solver or C++ compiler.
This directory is for optional regeneration and exploration provenance.

Tested discovery environment: Python 3.12.16, python-sat / PySAT 1.9.dev27,
CaDiCaL 1.9.5 via backend cadical195, g++ with C++17, Linux.

From the package root:

    python -B discovery/rebuild_upper.py --output discovery_rerun

The output directory must not already exist. The command generates the same
core CNF, obtains a new raw proof, compiles the custom hint converter, and then
runs the separate Python checker on the regenerated proof. It reports whether
the proof bytes match the delivered proof. Identical proof bytes can depend
on solver/build versions; correctness is established by the checker either way.
All children inherit the 27,500,000,000-byte address-space cap.

encode_cnf.py is the discovery encoder. verify_upper.py independently rebuilds
its CNF from the mathematical family rather than importing this encoder.
rup_hints.cpp checks each raw addition by reverse unit propagation, prunes
unused propagation reasons, then retains only dependencies of the empty
clause. The delivered verifier is a separate Python implementation and reads
only the final hinted proof. It accepts no RAT-only addition.

history/ preserves exploration scripts and selected result files. Those
scripts retain original relative paths and are not supported entry commands.
They are not imported by the verification programs. The first table-generator
source intentionally retains its syntax error as a development record.
The oversized first hint trace is represented by its size and SHA-256 only.
See reproduction/initial_attempts.md for stopped and unsuccessful attempts.
