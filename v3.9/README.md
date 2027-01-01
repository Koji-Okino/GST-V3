# Generative Structural Theory v3.9
## A Sharp Ring Threshold and the Cost of Optimal Short Reads

Koji Okino · SD Lab LLC · Release v3.9 · 12 December 2026  
DOI 10.5281/zenodo.25073559

At storage 62 or 63, simultaneous cellwise-optimal prefix reads are possible
exactly for 76<=N<=154 in the separated GST family. The positive construction
covers all storage times 30..63 on those rings. The two boundary rings 155 and
156 have consecutive endpoint exactly 61. A 45-state, 140-cell certificate
proves impossibility on every N>=155 throughout storage 62..77.

The universal all-ring endpoint remains open in 57..61. No universal guarantee
for storage 58..61 is asserted.

At N=155,156 and s=62,63, all 137 cells with deadlines at most five bits can be
optimal. Any valid five-bit assignment must have a class of at least three
states. The least full-record length preserving these short optima and still
recovering every cell is seven bits, versus six for unconstrained full recovery.
The explicit seven-bit code attains every short optimum and uses only one
extra read bit in each of the three larger cells. It is not all-cell optimal. In this particular table, T_{8,1} can also be
read in six bits; the API retains seven-bit reads for all three larger cells.

## Reproduce

Python 3.10+ with assertions enabled; NumPy for graph checks; POSIX resource
(Linux/WSL). Every entry script sets the address-space limit to
27,500,000,000 bytes. The graph checker uses one numerical-library thread.

    python -B build_evidence.py
    python -B verify.py
    python -B check.py
    python -B make_tables.py

The first regenerates four exact JSON files in memory and compares bytes.
The second checks supplied labels over all integer horizons and checks the
complete finite certificate without the constructor, searcher or encoder.
The third compares results.json and checks actual graph APIs and controls.
The fourth compares regenerated table and metric bytes. On the three generation
commands, --write-evidence explicitly enables writing; default checking never
replaces evidence. No SAT/SMT dependency is needed by these commands.

    python -B reproduction/run_reproduction.py

This Linux/WSL wrapper runs the four commands in order and refreshes logs,
per-child wait4 memory measurements, environment metadata and the run summary.

Run twice in a configured TeX installation to rebuild the English PDF:

    pdflatex -interaction=nonstopmode -halt-on-error -jobname=GST_v3.9_EN paper.tex

PDF bytes depend on the TeX installation and delivery provenance processing.
The standalone PDF and archived PDF are byte-identical. SHA256SUMS.txt covers
every other archive member. PROOF_ja.md is the only Japanese document; there
is no Japanese PDF.

## APIs

threshold.encode(row_s,s,mode='exact') receives neither future time nor history.
Exact mode covers N=76..154,s=30..63 and N=155,156,s=30..61. It retains minimum
full-record and common-horizon lengths. threshold.read_bits and recover use
the corresponding fixed cellwise prefix. Integers are read least-significant
bit first. Genuine graph-input conventions are inherited.

mode='short' covers only N=155,156,s=62,63. It stores seven bits, reads the
cell optimum when it is at most five, and reads seven in a six-bit cell.
This is a constrained optimum preserving short-cell reads, not the unrestricted
minimum storage length and not a code for arbitrary larger rings.

## Evidence and scope

catalog.json: eight codebooks for B_3=0..7 at storage 62 (285 distinct cells).
onset60.json: the B_3=8 storage-60 codebook (126 cells).
short_reads.json: the 137-cell five-bit witness and its seven-bit completion.
obstruction62.json: all 140 nonsingleton cells and 1,137 proof nodes checking
29,622 orientations, including every one of the 16,384 root orientations.

check.py uses direct lane evolution and actual observation histories on six
complete initial families. The larger-ring embeddings use the inherited exact
array jump and are identified separately. Candidate sets are compared by their
members. Full-checkpoint-assisted initial recovery is checked through 77.

Eleven modules are inherited byte-for-byte from the final GST_v3.8.zip named
in SOURCES.csv; UPSTREAM_SOURCES.csv preserves that version's source manifest.
The inherited v37_certificate.py standalone entry point is historical and is
not a v3.9 reproduction command. Use verify.py.

CHECKS.txt and reproduction/ record actual runs. REVIEW.md retains the review
questions and records the reported disposition. REVISION.md describes the
changes from draft 01 and the fresh limited release checks. ZENODO.md is the
canonical registration wording. The reported review is preparation-side work;
independent scientific verification remains open. Publication to Zenodo is by
Koji Okino.
