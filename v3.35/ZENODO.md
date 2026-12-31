# Zenodo registration text

Version: v3.35  
Resource type: Preprint  
Date: 2026-12-14  
DOI: 10.5281/zenodo.25149756  
Creator: Okino, Koji  
Affiliation: SD Lab LLC  
ORCID: 0009-0003-9273-9813

## Title

Generative Structural Theory v3.35 — Three Local Rewrites Are Optimal, and Every Minimizer Changes Only Record 3

## Description

Can changing more background records reduce the local rewrite cost? For the 1,962 count profiles requiring a background change in GST v3.34, we minimize the sum of the local rewrite distances over all background records, allowing any number of records to change. The minimum is three for every profile. Every minimizer changes record 3 alone and uses its interval from 273 to 247. The result holds for every one of the twenty retained local pairs and allows all admitted background endpoint choices.

For a record of height h with local contribution (a,b,c,e,f), the exact minimum local cost is a(h-a) + cf + be. The terms count event pairs forced to reverse order. A construction with four cut points in each of two rectangles attains the bound. All twelve admitted maximum-height background intervals have exactly the adjacent-swap rule graph, so inversion counts equal local rewrite distances in every minimum reusable rule system.

At total cost at most three, there are 69 nonempty record/cost scenarios and 432 distinct summed contributions within those scenarios. Exact residual capacity tests give 135,378 integer counts over the 1,962 profiles. Sixty-eight scenarios are impossible throughout. The only positive scenario uses record 3 at cost three, and it works for every profile. Separate palette-assignment and labeled-capacity enumeration reproduces every local contribution, scenario and count.

The complete optimal record-3 path set contains the forward pairs (0,3) and (1,4), or their reversals, according to the boundary and exception test of GST v3.34. The crossed leaf-order choices have local distance four and are excluded from the optimum. The forward-only, reverse-only and bidirectional classes contain 558, 480 and 924 profiles, giving 5,772 optimal profile/path-pair witnesses. All four endpoint choices at records 17 and 18 remain available. Across all 12,656 formal profiles, the minimum local cost is zero for 10,683 profiles, three for 1,962, and infeasible for eleven.

An 80,824-byte witness file and a 541,528-byte exact count file accompany the proof. Every optimal witness is reconstructed on all twenty retained pairs and four endpoint configurations, giving 461,760 optimal-history checks. A further 10,683 matching-history checks bring the total to 472,443. The archive includes classifications, local graphs, proof tables, constructors, examples and reproducible verification code. The objective excludes the retained record and exchanges between distinct records; it does not minimize the distance between complete interleaved histories or preserve a supplied history pair.

## Keywords

- Local rewrite distance
- Optimal background changes
- Inversion cost
- Capacity polynomials
- Finite obstructions
- Constructive certificates

## References

1. Okino, K. (2026). Generative Structural Theory v3.34 — Two Boundary Tests and Four Exceptions Determine Every Path Direction. SD Lab LLC. DOI 10.5281/zenodo.25149744
