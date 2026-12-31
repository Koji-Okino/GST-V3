# Existence-certificate format

`data/witnesses.bin` is exactly 227,626 bytes. Integers spanning more than one byte are unsigned little-endian.

1. Eight literal bytes: `G331W001`.
2. A 32-bit record count: 12645.
3. A 16-bit component count: 13.
4. A 16-bit record size: 18.
5. For each profile in lexicographic `(a,b,c,e,f)` order: five one-byte counts, followed by thirteen one-byte component-option indices.

Thus the length is `16 + 12645 * 18`. Reading must end exactly at the last byte. The profile list must be sorted, unique and equal to the full formal set minus the eleven explicitly specified exceptions.

## Component and option ordering

Rebuild the event poset for each canonical background interval in increasing record order. Use its lexicographically first saturated path to order events. Its connected components are taken in order of their smallest event index. This produces thirteen components.

Enumerate color words in lexicographic order over `0=neutral, 1=central, 2=boundary`. Retain words whose two nonzero color classes are order-convex and mutually incomparable. For each feasible central/boundary count pair, keep the first word. Sort those count pairs. For each, emit the A option first and the B option second.

For a component of size k and counts x,y, the two contribution vectors are `(k,0,x,0,y)` and `(0,x,0,y,0)`. `data/components.txt` records these vectors for the generator; the verifier reconstructs them and their actual colorings from the finite event-poset data.

## Why this is a certificate

Every row is a positive existence witness. The verifier checks every option and sums its contributions. It then constructs the eight-mark assignment, checks order preservation, reconstructs actual local paths and interleavings, and calls the inherited classifier. The profile list is compared with a separate complete enumeration of the 12,656 formal profiles.

The eleven absent profiles are excluded by a different proof: each would need two singleton comparability components, whereas every allowed maximum-height background has at most one. Their absence from a generator output alone is not evidence of impossibility.

The optional C++ generator builds reachable partial sums, retaining thirteen sorted frontier arrays, and backtracks one witness. All integer arithmetic is exact. Rebuilding reproduces the certificate and stage counts byte for byte. No frontier file is needed for checking the supplied existence certificate.
