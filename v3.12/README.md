# Generative Structural Theory v3.12
## Smallest Prefix Obstructions: Thirty-Seven at Six Bits, Thirty-Eight at Seven

Koji Okino · SD Lab LLC · Final release · 2026-12-12  
DOI 10.5281/zenodo.25093195

## Exact results

For the 140 distinct nonsingleton cells of one 45-state hidden layer on
N=155,156 at s=62,63:

- The smallest incompatible family has 37 cells at fixed six-bit storage.
- At every fixed length L >= 7, and at arbitrary finite length, the minimum
  is 38. Every family of at most 37 cells has a seven-bit solution.
- An explicit 38-cell obstruction is supplied, with all 38 one-deletion
  witnesses. Removing X gives a 37-cell family requiring exactly seven bits.
- The 21 conditions indispensable to every arbitrary-length obstruction are
  compatible by themselves; an explicit six-bit table is supplied.
- Adjoining X is a bijection from inclusion-minimal six-bit obstructions to
  inclusion-minimal arbitrary-length obstructions. Cardinalities shift by one.

The minimum is over distinct cell conditions, not over CNF clauses, times,
words or occurrences. Independent scientific verification remains open.
See RELEASE_NOTES.md for the review outcome and the scope of the new checks.

## Verify without a SAT solver

Python 3.10+, assertions enabled, NumPy, and POSIX resource (Linux/WSL):

    python -B verify_finite.py
    python -B verify_upper.py
    python -B check_graphs.py
    python -B make_tables.py

The defaults compare existing evidence. Only --write-evidence writes results.
All four programs set a 27,500,000,000-byte address-space soft/hard limit.

    python -B reproduction/run_reproduction.py

Run the wrapper on a working copy. It writes measurements to reproduction/
and replaces the corresponding logs there. It records Linux wait4 memory for
each child, elapsed time and exit codes, and checks the scientific input
hashes before and after each command. The final run is preserved in
release_checks/. The earlier runs in reproduction/ document development.

verify_finite.py reconstructs all cells from formulas and integer horizons,
checks 102 table profiles and the 575-node hitting-set lower-bound certificate.
verify_upper.py independently reconstructs the six-bit core CNF and checks
136,647 hinted RUP lemmas; it imports no SAT solver or discovery encoder.
check_graphs.py directly evolves both complete input families, constructs
actual observation histories and checks 39 frozen tables on hidden layers.
make_tables.py checks the four generated manuscript table/metric files.

## Evidence

- upstream/: byte-identical v3.11 classification and inherited X witness.
- evidence/optimal_core.json: the 38 explicit core IDs (0-based).
- evidence/mandatory.json: compatible six-bit table for the 21 mandatory cells.
- evidence/pair_repairs.json and mincore_witnesses.json: 42 six-bit correction
  witnesses used in the lower bound. Their exact violation sets are checked.
- evidence/lower_bound.json: exhaustive branch/packing certificate against
  a 16-element hitting set outside the mandatory 21 cells.
- evidence/core_deletions.json: 38 individually checked one-deletion tables.
- proofs/core38_lrup.json: hinted RUP refutation of the 38-cell core CNF.
- finite_results.json, upper_results.json, graph_results.json: checked totals.
- SOURCES.csv: identities of seven members copied from the actual v3.11 ZIP.

SAT was used for discovery. The optional discovery/rebuild_upper.py can
regenerate a proof using PySAT and a C++17 compiler, then check it independently.
It writes only to a new output directory and does not overwrite delivered
scientific evidence. See discovery/README.md for scope and dependencies.
Historical exploratory scripts are retained separately and are not entry points.

## Manuscript and limits

To compile from this directory using the same engine, run

    tectonic --untrusted --reruns 1 --keep-logs paper.tex

This produces paper.pdf. Keep the distributed PDF for byte comparisons.
Rebuilt PDFs can carry different timestamps and provenance metadata.

The delivered PDF was built with Tectonic 0.17.0, two TeX passes. Only the
English PDF is delivered separately. PROOF_ja.md is the sole Japanese document;
no Japanese PDF is included. The archive and standalone English PDFs match.

The finite result is conditional on the inherited GST graph classifications.
It does not enumerate all smallest or all inclusion-minimal obstructions,
classify all correction sets, extend sufficiency to larger rings, or resolve
the endpoint 57 <= E <= 61. The graph recovery counts concern the hidden
three-coordinate layers, not a new full-family encoder theorem.

See REVIEW.md for the seven review items and their disposition and HANDOFF.md for placement. Publication
to Zenodo is by Koji Okino; ZENODO.md contains registration text.
