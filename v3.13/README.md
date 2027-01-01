# Generative Structural Theory v3.13
## All 204 Smallest Prefix Obstructions and Their Exchange Distances

Koji Okino · SD Lab LLC · Preprint · 2026-12-12  
DOI 10.5281/zenodo.25093216

For the 140 distinct nonsingleton cells of a fixed-word hidden layer
at N = 155, 156 and storage times 62, 63, the complete minimum-size lists
have 204 members each. They have size 37 at six bits and 38 at every fixed
length of at least seven bits or when any finite length is allowed.
The two lists differ by the whole-layer cell X (ID 139). The one-exchange
components have 168 and 36 members. Two replacements per move suffice to
connect all members within either list, with diameter four. With up to r
replacements per move, the diameter is ceil(7/r) for every integer r >= 2.

Start with the eight-page English paper. PROOF_ja.md is the Japanese proof.
REVIEW.md summarizes the seven review topics and their evidentiary limits.
ZENODO.md contains the registration text and six references. Independent
scientific verification remains open.

## Four checks

Run from the unpacked directory under Linux or WSL with Python 3.10+,
assertions enabled and NumPy. No SAT solver or compiler is required here.

    python -B verify_cover.py
    python -B verify_union.py
    python -B verify_structure.py
    python -B check_graphs.py

Default commands compare results against existing files. The explicit
--write-evidence flag regenerates comparison outputs on a working copy.
It never generates a new proof. All four entry points enforce an address
space limit of 27,500,000,000 bytes. On a fresh extraction, before writing
any new logs, check archive contents with

    sha256sum --check --strict SHA256SUMS.txt

To record timings and RSS in a separate working copy, run

    python -B reproduction/run_reproduction.py

The wrapper replaces its output logs under reproduction/. The historical
copy in attempt01/ is separate. For additional query and exchange checks run

    python -B reproduction/check_queries.py

## Additional check of each catalogue member

    python -B reproduction/check_specializations.py

This optional Python standard-library check reads the raw labels and the
catalogue CSV and derives the cells from their coordinates. It uses separate
include/exclude branches to find all minimum hitting sets. It obtains 5,824
and 204 for the 42 and 51 edges, respectively, at minimum size 17 in each case.

The checker assigns one bit position of a Python integer to each catalogue
member. In each position it directly forbids all equalities excluded by the
38 cells, selects just that member and activates just its varying cells.
It rebuilds the 195,651 structural clauses in the numbering of the trace.
All 1,740 slots for gates and selectors are left empty. Those clauses are
unnecessary once these values are fixed.

For each lemma the checker assumes its negation in every position where
the lemma is still undecided or false. A position with no possible literal
in a hinted clause has reached a conflict. Otherwise the checker requires
one common possible literal across all remaining positions and sets it
true there. Every position must close for each lemma, including the empty
clause. A test with an unsupported empty clause must fail.

The script imports no project code. It shares the prefix interpretation,
clause numbering and proof trace with the main verification. Its output
is in reproduction/specializations.log. It supplements the four default
checks. It is outside the 33-file input inventory of their timing wrapper.
SHA256SUMS.txt covers the script and its output along with the other files.

## Find a family or a witness

The ID order is specified in Section 1. All IDs in data files start at zero.
The pair indices P, Q and R in the paper start at one.

- evidence/catalogue.csv lists each member in both regimes. The original
  example from v3.12 is row ID 203. The extension column omits the 21
  indispensable IDs listed in upstream/mandatory.json.
- evidence/cell_frequencies.csv maps all 140 IDs to names, read lengths,
  frequencies and class counts. Its last two columns use the 38-cell list.
- evidence/extensions.json holds the 204 sorted 17-ID extensions, ordered
  lexicographically. The other 21 IDs are added for the arbitrary-length test.
- evidence/deletion_index.json is a 204 by 38 array. Entry [i][j] gives
  the table to use after removing cell number j in the ascending 38-ID
  list for catalogue member i. The last column always deletes X.
- tables.witnesses() returns the indispensable ID set and 72 records.
  Each record is (labels, bits, violated IDs). Tables 0--19 come from
  upstream/classification.json in increasing indispensable ID order,
  table 20 from upstream/one_cell.json, 21--37 from upstream/pair_repairs.json,
  38--62 from upstream/mincore_witnesses.json, and 63--71 from
  evidence/new_tables.json. Only table 20 is seven bits.
- proofs/union_lrup.json contains the hinted RUP refutation. It is a
  restricted JSON proof format. The proof checker rebuilds all clauses
  from the formulas and the catalogue without the discovery encoder.

Use classify.py after running the checks. It returns a labeling or the ID
of an obstruction. Provide distinct integer IDs. Mode six accepts up to 37,
and any accepts up to 38. A returned seven-bit label set is a valid witness,
without a claim that its length is shortest for the query.

    python -B classify.py any 1 8 9 139
    python -B classify.py six 1 8 9 11 12 13 16 18 21 26 30 38 45 51 56 60 61 62 66 71 75 79 95 96 100 104 107 110 116 125 126 127 128 129 134 135 136

The second example returns catalogue ID 203. Applying any to its 37 IDs
gives the seven-bit witness for deleting X. Adding 139 in that mode gives
the 38-cell obstruction. The query program uses the verified results and
does not itself rerun the proof.

## Origin and scope

SOURCES.csv names thirteen unchanged files from the v3.12 archive.
check_graphs.py adapts its predecessor to 72 tables. The hinted propagation
routine in verify_union.py is retained from verify_upper.py of v3.12.
The CNF construction and combined refutation are new. See discovery/README.md,
CHECKS.txt and reproduction/initial_attempts.md for evidence boundaries.

Compile the manuscript with Tectonic 0.17.0 from the root directory.

    tectonic --untrusted --reruns 1 --keep-logs paper.tex

The saved PDF has additional provenance metadata. Its rendering and text
were compared against the compilation. See reproduction/pdf_delivery_check.json.
