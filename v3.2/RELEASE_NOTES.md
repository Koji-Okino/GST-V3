# GST v3.2 research draft 01
11 December 2026 · DOI 10.5281/zenodo.25053272

v3.1 counted global graphs conditional on a history. v3.2 counts histories conditional on a snapshot and gives the complete joint multiplicities. It also treats one-shot history encoding with the graph known only at the decoder. Prior reconstruction and observation theorems are explicit premises. SOURCES.csv identifies the v3.1 draft-02 archive used as the fixed baseline.

## Review handoff

Place this draft separately in V3/v3.2/work/draft01/ and preserve v3.1 and records 14 and 15. Suggested next reading and mathematical review: record 16.

1. Check time conventions: index i means packet i+1, and completion is included at t=T_i. Verify the upper bound on the last completed coordinate in both suffix cases.
2. Check that every counted prefix gives the same unrooted snapshot and that distinct gap vectors represent distinct initial classes. Compare the positive column entries and their total.
3. Check truncation from infinite to finite history labels one column at a time; undetected labels in different columns can still share a finite row.
4. Check the full 47-by-8 matrix, including both zero blocks and weights. Distinguish 82 occupied pairs, 52 singleton cells, 187 initial classes, and 23 histories for one two-packet graph.
5. Verify the lower bound from one completed two-packet word, reuse of symbols across lane types, and that the encoder can be computed from the observed history alone.
6. Compare the exact finite test populations and limitations in CHECKS.txt. Independent implementation and independent verification remain open.

After version confirmation, copy the ZIP and the standalone English PDF to both locations and compare the full SHA-256 after readback from each.

    L:\深度Ω\20260223ZENODO送付用\20260829全ては構造から\V3\v3.2\
    G:\マイドライブ\AI\V3\v3.2\

Zenodo upload is performed by the author after confirmation.
