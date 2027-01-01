# GST v3.3 research draft 01
11 December 2026 · DOI 10.5281/zenodo.25053307

The v3.2 archive with SHA-256 ad24bdef801f6c1b3a6df8e16c6fef3fd76fd8e90da4a07870e6dd618a749989 is the fixed baseline. The new recovery target is the initial graph class. At decoding time the graph and the finite local history are both supplied. The only extra message is a function of the earlier global graph at a single known checkpoint.

## Review handoff

Place the draft in V3/v3.3/work/draft01/. Suggested next entry: record 17, reading and mathematical review by Claude. Keep the v3.2 record 16 and baseline separate.

1. Check both implications in Lemma 1 and the role of the first detection, including singleton columns before detection.
2. Verify the last step of the equal leading plateau and the empty-suffix case in Theorem 1. Inspect N=108/109 and the witness at 77/78.
3. Re-derive the maximum final-cell bound and its attainment for m=j. Verify that the encoder computes its symbol without the final graph or the local history.
4. Test the rank for a two-coordinate tail. Check the one-packet and empty-tuple conventions, and the bounds 7 at N=120 and 78 at N=161.
5. Distinguish newly ambiguous inputs, occupied cells and ambiguities accumulated by each checkpoint. Review the separation between all-class array checks, adjacency samples and algebraic schedule checks.

After version confirmation, copy the ZIP and standalone English PDF to both destinations below. Read both files back from each location and compare the full SHA-256 values with the delivery message.

    L:\深度Ω\20260223ZENODO送付用\20260829全ては構造から\V3\v3.3\
    G:\マイドライブ\AI\V3\v3.3\

Zenodo upload is performed by Koji Okino.
