# Zenodo registration text

Version: v3.36  
Resource type: Preprint  
Date: 2026-12-15  
DOI: 10.5281/zenodo.25155695  
Creator: Okino, Koji  
Affiliation: SD Lab LLC  
ORCID: 0009-0003-9273-9813

## Title

Generative Structural Theory v3.36 — Thirteen Profiles Require Two Background Changes When Record 3 Stays Matched

## Description

In GST v3.35, every positive-cost optimum changes record 3 alone. What happens if the two histories must follow the same local path at record 3? We choose that common path freely and minimize the sum of background local rewrite distances, allowing any number of other records to change. Of the 1,962 profiles that previously required a change, 908 can still be realized by changing one record, 13 require two, and 1,041 become infeasible.

The 13 profiles require two changes even with no cost limit. Their minimum cost is 22, and every minimizer changes exactly records 7 and 17, at costs 12 and 10, respectively. Writing the profile as (a, 41−a−e, a−f, e, f), the three ranges are (e, f) = (5, 3) with 17 ≤ a ≤ 21, (3, 5) with 19 ≤ a ≤ 23, and (5, 5) with 19 ≤ a ≤ 21.

Across all 12,656 formal profiles, the minimum is 0 for 10,683 profiles, 5 for one, 10 for 314, 12 for 593, and 22 for 13. The remaining 1,052 are infeasible. The classification holds for each of the 20 retained local pairs and all eight admitted background endpoint configurations. A saturated boundary consists of whole components of comparable events. Their sizes give the lower bounds and explain the obstructions. We prove that the zero-cost class coincides exactly with the matching class of GST v3.35.

The exceptional profile (21, 14, 14, 5, 7) has two optimal choices, changing record 7 alone or record 17 alone. An exhaustive test of 145 scenarios and 1,807 contribution sums excludes every other pattern at cost at most 5. A separate min-plus computation retains every optimal set of changed records and reproduces the classification on all 12,656 profiles. Its final stage contains 1,318,424 reachable states.

A 14,768-byte certificate supplies 922 witnesses for profiles and their optimal sets of changed records. Reconstructing them across 20 retained pairs and eight endpoint configurations gives 147,520 positive-cost checks. A further 10,683 matching checks on a representative pair and endpoint configuration bring the total to 158,203. The archive includes the proofs, classification tables, constructors and verification code. The objective excludes rewrites on the retained record and exchanges between distinct records, so it differs from the distance between complete interleaved histories.

## Keywords

- Constrained local rewrites
- Matched records
- Saturated boundaries
- Min-plus dynamic programming
- Optimal changed-record sets
- Constructive certificates

## References

1. Okino, K. (2026). Generative Structural Theory v3.35 — Three Local Rewrites Are Optimal, and Every Minimizer Changes Only Record 3. SD Lab LLC. DOI 10.5281/zenodo.25149756
