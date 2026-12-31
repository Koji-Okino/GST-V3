# Zenodo registration text

Version: v3.39  
Resource type: Preprint  
Date: 2026-12-15  
DOI: 10.5281/zenodo.25192956  
Creator: Okino, Koji  
Affiliation: SD Lab LLC  
ORCID: 0009-0003-9273-9813

## Title

Generative Structural Theory v3.39 — Exact Distances between Cost-22 Path Tuples, with Diameter 110

## Description

How far apart can two minimum-cost path tuples be when every intermediate tuple must remain feasible? For the thirteen profiles of GST v3.38, we determine the exact distance between every pair of cost-22 tuples, with the common path at record 3 fixed. Distances are measured in the full feasible tuple graph, so intermediate costs may exceed 22.

Let E count differences of event-pair order within the connected components of the five active local posets. Let X count cross-component order differences between the common paths at record 15. The exact distance is 2(E+X) for equal orientations and 84+2E for opposite orientations. The latter exceeds the unrestricted product distance by exactly 40−2X. Reversing one tuple is the special case E=X=0.

Every endpoint pair admits a shortest walk that also minimizes the maximum local cost and the maximum number of changed records. Distinct endpoints of the same orientation need cost ceiling 23; opposite orientations need 42. At most three changed records suffice. In the opposite-orientation construction, all internal and neutral adjustments occur at a cost-30 stage, using only one additional unit of cost during each paired adjustment.

For each of the three equal-boundary profiles, the 217,728 cost-22 tuples have restricted diameter 110. Their distances are precisely the even integers from 0 through 66 and from 84 through 110. Each of the other ten profiles admits one orientation and has diameter 66. For each equal-boundary profile and fixed common path at record 3, the distance-generating polynomial counts 47,405,481,984 ordered endpoint pairs, including diagonal pairs. Exactly 2,032,128 of these pairs attain distance 110.

A separate C++ calculation obtains 2,313,053 local ordered-pair distances by breadth-first search. For each of 2,286,144 ordered path pairs at record 15, it minimizes the excursion length over all 144 positive signed pairs. The archive also verifies 25,492 structured walk constructions, 2,080 constructions across profiles and endpoint configurations, and 192,640 complete history-pair reconstructions.

One move changes one local path by an adjacent incomparable-event swap. The retained ordered pair and all local endpoints remain fixed. Cuts and interleavings may be chosen anew without charge. The results concern feasible path tuples, not distances between fixed complete interleaved histories or the diameter of the entire feasible graph. Tuples with different common paths at record 3 lie in disconnected copies.

## Keywords

- Reconfiguration graphs
- Exact distances
- Cost barriers
- Linear extensions
- Distance distributions
- Feasible path tuples

## References

1. Okino, K. (2026). Generative Structural Theory v3.38 — Reversing a Cost-22 Path Tuple Requires 84 Moves and a Cost Ceiling of 42. SD Lab LLC. DOI 10.5281/zenodo.25155746
