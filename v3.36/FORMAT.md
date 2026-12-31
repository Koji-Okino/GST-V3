# Exact formats — GST v3.36 final version

All indices are zero-based. Text files use UTF-8 and LF. Binary integers are unsigned little-endian. Profiles are lexicographically ordered (a,b,c,e,f). Path indices are those of the inherited finite model, not new labels.

## Classification

results/classification.csv has columns `a,b,c,e,f,minimum_local_rewrites,optimal_support_family_mask`. Cost -1 means impossible under p_3=q_3. Otherwise the possible values are 0, 5, 10, 12, 22.

The support code is 0 for {}, 1 for {7}, 2 for {17}, 3 for {7,17}. The family mask is the sum of 2^code over permitted optimal supports. Thus the six cost/family classes are (-1,0), (0,1), (5,6), (10,4), (12,2), (22,8). This is a family of supports, not a mask of record numbers. It does not count local paths or complete histories.

results/classification_summary.json gives exact cardinalities and expected coverage. Its matching_partition field gives disjoint counts. Assign a profile to the first applicable group in the following order.

| Key | Condition | Size |
| --- | --- | ---: |
| unit | A1 or B1 | 1,045 |
| double_three | A3 and B3 | 7 |
| other_three_or_five | At least one saturated boundary of size 3 or 5 after the preceding exclusions | 920 |
| special | (21,14,14,5,7) | 1 |
| complement | All remaining profiles | 10,683 |

The complement test uses the full nine-record capacity polynomial, the subset-sum construction, the preceding matching predicate and the new decision rule. Executed coverage and resource measurements are in the readback receipts.

## Witness certificate

data/restricted_witnesses.bin has a sixteen-byte header:

| Offset | Width | Meaning |
| ---: | ---: | --- |
| 0 | 8 bytes | ASCII G336W001 |
| 8 | uint32 | 922 rows |
| 12 | uint16 | 3 nonempty support types |
| 14 | uint16 | 16 bytes per row |

Each row has five one-byte profile counts, one support-code byte, a uint16 record-7 local-option index, a uint16 record-17 local-option index, and three uint16 capacity masks A, A-central and B-central. The local index is 65535 for an unused record. Active indices address the lexicographically ordered local contribution list from records.record_data. The row keys (profile,support) are sorted and unique. Total length is 16+16*922=14,768 bytes.

Capacity mask bits follow records (2,3,7,12,14,15,16,17,18). Changed records are excluded from the masks. A selects remaining records assigned to rectangle A; A-central and B-central select central-capacity groups. Unused capacity is neutral. Record 3 stays in these matching groups. Both its admitted endpoints have the same eighteen weight-zero contributions.

The same certificate is transported to every retained pair and endpoint triple; it does not specify the only optimal local paths or enumerate all optimal histories.

## Exceptional scenarios

results/special_scenarios.csv has `id,records,costs,kernels,count`. Semicolons separate record and cost entries. Scenarios are ordered by positive-record count, lexicographic record set, then lexicographic positive cost tuple. Available changed records are 2,7,12,15,17. Total cost is at most five. Empty contribution sets are omitted.

Each kernel is a distinct sum of local contributions. Duplicate decompositions are removed. The count sums exact residual labeled four-group capacity allocation counts over these kernels. It is not a history count, local-coloring count or count of kernel decompositions. There are 145 rows and 1,807 kernels. Only {7} at cost 5 and {17} at cost 5 are positive, with count twelve each.

## Independent min-plus calculation

Local posets and their eight-point assignments have the inherited formats. results/local_options.csv has 1,226 rows over twelve endpoint intervals. The independent calculation uses canonical endpoints, restricting record 3 to weight zero. Endpoint equivalence is checked separately.

The C++ state code is ((((a*42+b)*42+c)*42+e)*42+f). Values use uint8, with 255 denoting unreachable; all reachable costs are below this sentinel. Two dense cost arrays and two uint32 support arrays are used, with active-state lists. All five coordinates remain at most 41, so adding encoded local contributions has no base-42 carry.

For the internal support bitset, first assign bits 0,1,2,3,4 to records 2,7,12,15,17. Each optimal changed-record subset is a five-bit mask m; bit m of the uint32 family is set. Adding a positive local cost shifts that family by 2^i for the current record's bit i. Records are processed once, so this operation sets a previously absent bit in every subset and introduces no collisions. On the formal domain the only permitted subset masks are 0,2,16,18, which are converted to the compact public family mask above.

Processing order is 15,7,17,2,12,3,14,16,18. Reachable-state counts are 394, 10,664, 86,620, 183,282, 350,374, 620,566, 811,698, 1,040,702, 1,318,424. No cost bound or changed-record-count bound is used in this recurrence. The output includes all 12,656 formal profiles, including impossible ones.

## Histories and coverage

The 922 witnesses yield 922*20*8=147,520 actual-history inputs. The matching sweep checks 10,683 profiles on one retained pair and canonical endpoints, giving 158,203 core inputs. Sixteen saved request/result examples are separate. Actual histories use the inherited JSON fields ideal, digits, intervals, first and second. A classifier's full-history lower bounds or gaps are not the optimized objective here.
