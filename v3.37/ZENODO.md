# Zenodo registration text

Version: v3.37  
Resource type: Preprint  
Date: 2026-12-15  
DOI: 10.5281/zenodo.25155711  
Creator: Okino, Koji  
Affiliation: SD Lab LLC  
ORCID: 0009-0003-9273-9813

## Title

Generative Structural Theory v3.37 — Cost 29 Requires Three Changed Records, but Two Suffice at Cost 32

## Description

Can the minimum number of changed background records decrease when the exact local rewrite cost increases? For all thirteen profiles of GST v3.36 that require two changes when record 3 stays matched, the answer is yes. Two changed records suffice at cost 28, at least three are necessary at cost 29, and two suffice again at cost 32. The requirement is an exact sum of shortest local distances. With an upper budget of 29, the cost-22 solution remains available.

Every integer cost from 22 through 55 is attainable. With exactly two changes, records 7 and 17 give costs 22 through 28, and records 7 and 15 give costs 32 through 39. Records 15 and 17 give costs 30 through 39 precisely for the three profiles with both boundaries of size five. No other pair is feasible. For every fixed set of changed records, the attainable costs form a single integer interval.

Three signs at records 7, 15 and 17 decide whether a prescribed ordered tuple of background paths can realize a profile. Each sign records whether two whole event components exchange their order and in which direction. One cost-22 tuple and its reversal cover all thirteen profiles. No single ordered tuple does.

A generating function counts each feasible tuple once, even when several assignments of events to the four regions realize it. For a fixed retained pair and endpoint configuration with record 3 ending at 247, each unequal-boundary profile admits 97,438,629,888 ordered tuples and each equal-boundary profile admits 209,484,693,504. Changing that endpoint to 260 divides every count by four, separately at each cost and each set of changed records.

The archive supplies 2,512 witnesses covering all feasible combinations of profile, changed records and cost. Reconstruction on twenty retained pairs and eight endpoint configurations gives 401,920 history-pair checks. A separate calculation examines all 16,777,216 block colorings and computes distances for 2,313,053 ordered local path pairs by breadth-first search. It reproduces the complete distribution. Counts exclude multiplicities from cuts and interleavings. The objective excludes rewrites on the retained record and exchanges between distinct records.

## Keywords

- Local rewrite distance
- Optimal changed-record sets
- Linear extensions
- Exact cost spectra
- Generating functions
- Constrained path pairs

## References

1. Okino, K. (2026). Generative Structural Theory v3.36 — Thirteen Profiles Require Two Background Changes When Record 3 Stays Matched. SD Lab LLC. DOI 10.5281/zenodo.25155695
