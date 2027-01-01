# Generative Structural Theory v3.7
## A Prefix Obstruction to Simultaneously Optimal Checkpoint Reads

Koji Okino · SD Lab LLC · Final release · 12 December 2026  
DOI 10.5281/zenodo.25073527

This version distinguishes a repairable failure of the v3.6 rank from a failure
of every immutable binary prefix record. Read lengths are chosen from decoder
side information before any record bit is inspected and are fixed within a cell.
The unknown future decoding horizon is the key distinction from the separate
horizon-aware construction.

## Results

- For every N >= 151, storage s=78 or 79 admits no record attaining all cellwise
  fixed-length lower bounds at every future horizon, regardless of total length.
  A 22-state, 54-cell certificate uses deadlines of at most four bits. Its
  verifier checks 25 proof nodes and 87 component orientations.
- On 76 <= N <= 152, precisely N=151,152 with s=78,79 fail. Every other s>=30
  has a code retaining the minimum full binary length and every minimum common
  horizon prefix length. The finite catalog has 182 nonempty hidden-layer cases:
  181 feasible codebooks and one infeasible case. Seven additional empty-layer
  controls at s=30 are included.
- At N=149, s=56, t=108, the 15-candidate cell now needs four bits. Full storage
  stays at five bits. The single record works at all future horizons.
- For every N >= 155, storage s=66 or 67 is also impossible. The second
  certificate has 45 states, 151 cells, 484 proof nodes and 4,020 orientations.
  This occurs while the full checkpoint plus decoder history still determines
  the initial class. The universal early-storage guarantee can end no earlier
  than 55 and no later than 65; its exact endpoint is open.
- If the decoding horizon is public at storage, every cellwise lower bound can
  be attained for arbitrary parameters. Hidden-first decoder cells form a nested
  chain; the horizon-aware encoder numbers that chain without using history.

These claims are conditional on the preceding GST structural classifications.
The negative results are exact finite certificate proofs with ring embeddings;
the positive small-ring classification uses exact finite witnesses and analytic
reductions. Independent verification remains open.

## Reproduce

Use Python 3.10+ with assertions enabled and POSIX resource (Linux/WSL) for the
entry scripts. The finite graph checker additionally requires NumPy. Entry scripts set the address-space
limit to 27,500,000,000 bytes. The graph checker uses one numerical-library thread.

    python -B build_evidence.py
    python -B verify_certificate.py
    python -B check.py
    python -B make_tables.py

The first command regenerates catalog.json, obstruction.json and
obstruction_66.json in memory and requires exact UTF-8 byte agreement. The
second rebuilds the certificate input sets by row/triangle formulas and checks
both traces without importing the searcher or GST evolution modules. The third
requires exact results.json byte agreement after full-family array tests.
`--write-evidence` on the first and third commands is the explicit initial
generation mode only. No SAT/SMT solver is needed.

Run twice to rebuild the English paper:

    pdflatex -interaction=nonstopmode -halt-on-error -jobname=GST_v3.7_EN paper.tex

PDF bytes may depend on the TeX installation and build timestamp. The delivered
standalone PDF and archive PDF are byte-identical. SHA256SUMS.txt covers every
other member. PROOF_ja.md is the Japanese proof; no Japanese PDF is included.

## APIs and cost model

- `joint.possible(n,s)` gives the complete classification on N=76..152.
- `joint.encode(row_s,s)` freezes one record without a future time or history.
- `joint.read_bits(row_t,history,s,t)` returns the cell lower bound where the
  joint code exists; `joint.recover(...)` reads that prefix.
- `joint.recover(...,mode='global')` accepts the unchanged public-horizon length.
- `horizon.encode(row_s,s,t)` deliberately knows the future time at storage.
  `horizon.recover(...)` reads the cellwise minimum prefix.

Bit order is LEAST SIGNIFICANT FIRST. Candidate enumeration and codebook
construction are not charged as read bits. These finite reference APIs cover
N=76..152 and use inherited genuine-input conventions; they are not efficient
arbitrary-size graph codecs. The general horizon-aware theorem is an existence
construction. Catalog labels are binary codewords and are not claimed to use
the minimum possible integer alphabet. Their bit lengths have the stated optima.

Supporting arbitrary future horizons requires retaining the full record.
Request/transport overhead, non-prefix access and interactive protocols are
outside the model. The impossibility proof still holds if more bits are stored.

## Files and provenance

`cells.py` builds exact coordinate cells. `prefix_search.py` implements the
recursive search. `verify_certificate.py` is a separately written verifier.
`catalog.json` contains positive witnesses and the one small-range failure;
the two obstruction files contain full finite proof traces. Eight upstream
modules are inherited byte-for-byte; SOURCES.csv identifies their v3.6 source
archive and hashes. UPSTREAM_SOURCES.csv retains its manifest.

The complete-family tests use direct lane updates and actual observation
histories. Additional relabelled adjacency samples use the inherited exact
jump and graph reader. This is author-side reproducibility work, not an
independent scientific verification. Review focus is listed in REVIEW.md.

## Release record

The final release corrects the PDF rendering of `--write-evidence` and updates
release labels. Mathematical statements, executable source, codebooks and both
certificate files are unchanged from research draft 01. See RELEASE_NOTES.md
for provenance, the scope of the supplied review report, and release checks.
