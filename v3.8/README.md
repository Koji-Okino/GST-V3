# Generative Structural Theory v3.8
## Two-History Compatibility for Optimal Checkpoint Reads

Koji Okino · SD Lab LLC · Final release · 12 December 2026  
DOI 10.5281/zenodo.25073539

## Results

- Every N>=76 and every 30<=s<=57 admit one horizon-independent record attaining
  every decoder cell's minimum fixed prefix length, while retaining the optimal
  full-record and public-horizon common prefix lengths.
- A classical two-laminar balancing lemma gives the construction. Each fixed
  history's future fibers are laminar; the hidden-first layer has only histories
  d=0,1 at storage 56 or 57. The encoder does not receive the actual history.
- Every N>=155 and every 64<=s<=77 fail simultaneous cellwise optimality,
  regardless of stored length. A 45-state / 146-cell finite certificate has
  726 nodes and 7,888 orientations. Its deadlines use at most five bits.
- At s=76,77 the same obstruction is preserved by a bijective state renaming.
  Full checkpoint plus history still recovers the initial class on 64..77.
- The exact universal consecutive guarantee endpoint remains open in 57..63.

The general GST conclusions use the prior structural classifications. The
balancing fact is classical, not a new discrepancy theorem. The prefix result
is its iterative application. Independent scientific verification remains open.

## Reproduce

Use Python 3.10+ with assertions enabled, NumPy for graph checks, and POSIX
resource (Linux/WSL). Entry scripts set the address-space limit to
27,500,000,000 bytes; the graph checker uses one numerical-library thread.

    python -B build_evidence.py
    python -B verify.py
    python -B check.py
    python -B make_tables.py

The first command regenerates catalog.json and obstruction_64.json in memory
and compares exact UTF-8 bytes. The second verifies supplied codewords using
every integer horizon and checks the complete finite proof trace. It does not
import balanced.py, early.py, prefix_search.py or build_evidence.py. The third
requires exact results.json bytes and checks the graph APIs. The fourth regenerates the paper tables and metrics in memory and compares
their exact UTF-8 bytes. No SAT/SMT solver is required.

`--write-evidence` on build_evidence.py, check.py or make_tables.py is an
explicit generation mode. Default checking never replaces supplied evidence.
verify.py validates the supplied labels and complete proof trace rather than
regenerating their JSON serialization.

`python -B reproduction/run_reproduction.py` runs these four commands in order
and refreshes the logs, run summary and environment metadata.

Run twice to rebuild the English PDF:

    pdflatex -interaction=nonstopmode -halt-on-error -jobname=GST_v3.8_EN paper.tex

PDF bytes can depend on the TeX installation and delivery processing. The
distributed standalone PDF and archived PDF are byte-identical. SHA256SUMS.txt
covers every other member. The Japanese proof is PROOF_ja.md; there is no
Japanese PDF.

## APIs

- `balanced.prefix_code(n, first, second)` constructs labels for two laminar
  families on range(n). Input families are validated. Labels are integer binary
  codewords; transmit least-significant bit first.
- `early.encode(row_s,s)` freezes a full record without a future time or history.
- `early.read_bits(row_t,history,s,t)` returns the cellwise optimum.
- `early.recover(...,mode='adaptive')` reads that prefix; `mode='global'` uses
  the established minimum common-horizon length.

The graph APIs use inherited genuine-input conventions and require N>=76,
30<=s<=57 and t>=s. The reference encoder limits each hidden layer to 4,096
states and the decoder limits a candidate cell to 4,096 states. The theorem is
not restricted to that enumeration budget. This is not a large-instance codec.

The complete record is retained for arbitrary future horizons. Record access
is a fixed cellwise prefix, chosen before any record bit is inspected. Codebook
construction, candidate enumeration, computation and request/transport overhead
are outside the read-bit objective.

## Evidence and provenance

The positive catalog has 112 cases and 8,587 distinct cells. Direct lane
evolution and actual local observation histories are checked on six complete
initial families (9,668 classes, 435,060 input/time checks). Five further cases
cover all B=3 coordinate tuples for a single fixed word at each dimension 4..8;
these add 25,300 input/time checks, but are not complete all-word ring families.

The combined checks compare all 316,020 saved candidate sets and verify both
cellwise and common-length decoding. There are 20,845 positive one-bit-short
collision checks. The negative certificate is realized on five rings and all
14 storage times 64..77, giving 10,220 cell checks through the inherited exact
array jump. Two full-adjacency relabelling controls are also included.

Eleven modules are inherited byte-for-byte from the final GST_v3.7.zip identified
in SOURCES.csv. The inherited verifier is named v37_certificate.py here; its
contents are unchanged. UPSTREAM_SOURCES.csv preserves the v3.7 source manifest.
The inherited verifier's historical standalone entry point is not a v3.8
command; use verify.py as documented above.

CHECKS.txt and reproduction/ record actual default-mode runs. REVIEW.md records
the received review summary and its limits; RELEASE_NOTES.md records the
release corrections. ZENODO.md is the canonical registration wording.
Publication to Zenodo is by Koji Okino. Independent scientific verification
remains open.
