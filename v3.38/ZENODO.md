# Zenodo registration text

Version: v3.38  
Resource type: Preprint  
Date: 2026-12-15  
DOI: 10.5281/zenodo.25155746  
Creator: Okino, Koji  
Affiliation: SD Lab LLC  
ORCID: 0009-0003-9273-9813

## Title

Generative Structural Theory v3.38 — Reversing a Cost-22 Path Tuple Requires 84 Moves and a Cost Ceiling of 42

## Description

Can two feasible path tuples of the same cost be connected without passing through a much higher cost? For each of the three GST v3.37 profiles with both boundaries of size five, every cost-22 ordered tuple of background paths and its reversal are feasible. We prove that any sequence preserving feasibility needs at least 84 moves and reaches local cost at least 42. A four-phase construction attains both bounds simultaneously and changes at most three records. The unconstrained tuple distance is 44.

One move swaps adjacent incomparable events in one local path on one side. The retained ordered path pair and all local endpoints stay fixed. Every intermediate tuple must realize the same profile, but cuts and interleavings may be chosen anew. Their changes are not charged. The cost at a tuple is the sum of shortest local distances, rather than the length of the sequence used to reach it.

We determine the connected-component count at every upper cost ceiling for all thirteen profiles of GST v3.37. With the common path at record 3 fixed, the feasible set is the union of two sign-defined regions for unequal boundaries and six for equal boundaries. Each region consists of isolated vertices at its minimum cost and becomes connected one unit above it. Distinct compatible regions first intersect at cost 42. At that ceiling the whole graph is connected. At ceilings 30 and 32, the equal-boundary class has 60,482 and 36,292 components, respectively, because new minimum-cost vertices appear before they connect.

If the common path at record 3 varies across vertices, a single-path move cannot change it while preserving equality. The graph is then a disjoint union of eight copies when that record ends at 247, or two when it ends at 260.

The archive provides an explicit constructor and verifies all 54,432 essential cost-22 reversal walks, comprising 4,626,720 walk-vertex occurrences. Every walk has 84 moves, maximum cost 42 and maximum changed-record count three. A separate C++ calculation computes distances for 2,313,053 ordered local path pairs by breadth-first search and verifies the local descent and connectivity properties. Reconstruction of the standard walk on three profiles, twenty retained pairs and eight endpoint configurations gives 40,800 complete history-pair checks. The results concern feasible local-path tuples, not rewrite distances between fixed complete interleaved histories.

## Keywords

- Reconfiguration graphs
- Cost barriers
- Linear extensions
- Connected components
- Local rewrite distance
- Feasible path tuples

## References

1. Okino, K. (2026). Generative Structural Theory v3.37 — Cost 29 Requires Three Changed Records, but Two Suffice at Cost 32. SD Lab LLC. DOI 10.5281/zenodo.25155711
