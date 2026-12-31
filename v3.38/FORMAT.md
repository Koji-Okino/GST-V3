# GST v3.38 — Data conventions

All indices are zero-based. Text is UTF-8. Profiles are (a,b,c,e,f). Boundary order is (f,e). Classes L, R, D mean (3,5), (5,3), (5,5). All component counts fix one common local path at record 3 as well as one retained pair and one endpoint configuration.

## Tables

| File | Rows | Meaning |
|---|---:|---|
| results/local_audit.csv | 11 | Five unrestricted local pair spaces and six nonzero-sign spaces. `min_pairs` counts minimum vertices. `sublevel_vertices` counts cost at most min_cost + 1. `descent_checks` counts all nonminimum states in the indicated space. A pair can occur in both an unrestricted row and a signed row. |
| results/chambers.csv | 10 | Regions for L, R and D, with minimum cost and minimum-vertex count. Repeated patterns belong to different profile classes. |
| results/intersections.csv | 8 | Nonempty intersections between distinct regions, one each in L and R and six in D. Each has minimum cost 42. |
| results/components.csv | 57 | Ceilings 0 through 56, inclusive. The graph uses cost at most the ceiling. The theorem gives the same final value for every larger ceiling. |
| results/sign_edges.csv | 20 | Edges in the feasible exact-sign graph: four in L, four in R and twelve in D. This is a quotient used to check region membership, not the full tuple graph. |

Signs and patterns are strings in record order (7,15,17). A star is free; zero is the complement of the two whole-component reversals and can have positive cost. Preserve signs as strings.

## Reversal example

examples/reversal.json contains the profile, retained pair, endpoint triple, sharp bounds and the 85 vertices of the standard walk. At each vertex, `paths` maps every positive-height background record (2,3,7,12,14,15,16,17,18) to two local path indices. `cost` is the sum of shortest local distances at that vertex. `changed` lists records with unequal paths. Each consecutive pair of vertices differs by one adjacent incomparable-event swap in exactly one path. The retained record 6 is fixed separately.

The endpoint order is (lower3,lower17,lower18). To transfer record 17 between its two endpoints, index events along path zero and preserve the resulting event sequence. Both sides transfer separately. Record 18 is a chain at either endpoint. Record 3 is fixed at any common path available at its endpoint.

## Verification counts

The 54,432 essential walks vary the minimum signed pair at 7 (three choices), at 17 (six choices), the common path at 15 (1,512 choices), and the orientation (two choices). The four choices of unchanged matched paths at 2 and 12 are omitted from construction because they are fixed throughout and have no effect on adjacency or cost. Multiplying by four covers every cost-22 tuple for a fixed common path at 3.

There are 85 vertices per walk, hence 4,626,720 occurrences. The verifier caches their signs and costs by the three active special-record pairs; this yields 1,161,648 distinct essential vertices. It checks the local routes for every phase and every choice before composing the walks. The complete-history reconstruction uses the standard walk only, at all 3 × 20 × 8 choices, and uses the last common path at 3 for each endpoint.

The C++ program reads only data/posets.txt. It enumerates linear extensions, generates adjacent-swap edges and computes all ordered-pair distances by BFS. It checks strict descent in each of the eleven local spaces and connectivity at one unit above each minimum. Its component-count calculation combines these local data with the six sign patterns stated in the paper. It does not enumerate the full global tuple graph.
