# GST v3.15 verification record

13 December 2026 · DOI 10.5281/zenodo.25107704

The release keeps the 52 monitored inputs unchanged. Section 3 now explains why each of the two intersections with Z is nonempty. The inclusion–exclusion program describes a separate calculation that shares group data. The paper makes explicit the two directions of the six-bit correspondence, the domain of the 23 tests and the convention for padding retained labels.

## 1. What is counted

The objects are unordered families of attainable violation sets. A strict decrease by inclusion preserves coverage and lowers the total number of violations. In a minimum cover, duplicate or comparable entries would let one discard a record. Therefore every reduction retains the number of records. The reduction path need not be unique.

A witness satisfying cell 139 truncates to six bits, as does every stronger witness. The forced singleton violation of 139 is the only set removed when passing from 66 records for the 38-cell bound to 65 for the 37-cell bound. Adding dictionary entry 20 reverses this map on reduced minimum profiles. In the unrestricted-length case, fixed widths of at least seven can use zero padding.

## 2. Equality and the two three-record classes

The inherited lower bound is 21 + 10 + 6 + 29. A unique solver for a deletion at a base cell would have to solve every compatible one-cell extension. For a cell in J this would give a forbidden single exception. At 61 and 62 a record satisfying the extra cell must violate some cell of Z, since otherwise it would solve the forbidden enlarged union.

The intersection calculation gives 32 closed sides. After applying the nine and fourteen exclusion tests and discarding pairs with either side excluded, four unordered pairs survive at 61 and one at 62. The requirements force separate roles for the two records satisfying the extra cell and a third that violates it. The sides themselves are not additional counting choices.

## 3. Completeness of the local lists

The 40 lists contain 213 entries with 201 distinct violation sets. Together with the 21 forced singletons these give 222 distinct sets. Labels were evaluated directly and the sets form an antichain. The local refutation checks all 63 obligations with the depth-six split constraints included. Pair formation leaves 193 sets across 36 disjoint group supports. Their 329 options give 1,241,210,880,000 distinct candidates. There are 47 fixed records and 19 selected in the 15 variable groups.

## 4. Recognizing full coverage

The 49 nonempty products of failing options are incomparable. The global refutation allows multiple flags per group and excludes a nonempty product outside all 49. Of 175,926 final masks, 23 are singletons. Every nonempty mask meets the set of those 23 indices. A compatible query that rejects one singleton representative must have its failure set inside that representative's unique maximal failure set. It cannot reject another singleton representative. The minimum concerns a fixed suite on the product in Section 4.

## 5. Enumeration, cost and indexing

Forward and suffix counts both give 2,288,053,248 profiles. The inclusion–exclusion calculation merges intersections to 8,676 terms and reproduces all 408 nonzero coefficients. There are 139 possible and 49 universal sets at the 38-cell bound. Removing the singleton of cell 139 lowers both counts by one. Exactly 49,152 profiles in each regime attain the least total of 216 or 215. Among them 512 attain maximum original overlap, 52 or 51. The v3.14 example is at zero-based index 580748061.

The primary index check runs 370 round trips and the supplementary count checks 1,000 more. The release also exercises the query entry point in both regimes against the full catalogue and all single-deletion occurrences. The check uses low-bit residues of the actual labels to validate each positive answer. See `reproduction/check_queries.py` and `reproduction/queries.log`.

## 6. Original records

Containment in the old violation sets rules out exactly IDs 23, 42, 43, 50, 52, 58 and 67. This fixes the retained subset at maximum retention. The 65 retained records leave 240 smallest failures, of which 204 are incompatible and 36 require repair. The union of the latter has 44 cells. Role 62a gives exactly eight minimum-size violation sets for the additional record. The two regimes retain 65 and 64 original records without a reduction restriction, or 57 and 56 under reduction. Four example designs and the eight choices in both regimes were checked.

## 7. Reproduction and scope

All 30 inherited files matched the v3.14 release archive byte for byte. The discovery replay reconstructed the 40 lists and 49 maximal failure sets. Both regenerated hinted proofs matched the archived bytes. Each trace passed the main and separate implementations using the same encoding. The primary verifiers rejected six malformed controls per new proof.

The graph run considers both ring sizes, both storage times and the specified decoding horizons through 115 plus 135. In each setting all 14 canonical words yield the 140 cells. The 147 label representatives give 65,053,380 recoveries over 442,540 saved-state cases. The 6,886,768 optimal-read checks count required nonsingleton cell occurrences. The interpretation uses the earlier graph classifications. These are author-side reproducibility checks. Independent scientific verification remains open.
