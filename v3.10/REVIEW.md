# Review focus for GST v3.10 final v3.10

Date: 2026-12-12
DOI 10.5281/zenodo.25073586

1. Confirm the objective domain: 140 distinct nonsingleton saved-state subsets
   in a fixed-word hidden layer, not initial-state multisets or a count of
   all repeated decoder occurrences. A is an unweighted finite sum.
2. Reconstruct every cell at storage 62 and 63. Check all six-bit labels and
   that T_{6,2} alone requires one extra bit. Verify its unique four-bit
   collision (labels 14 and 30), and the inherited lower bounds M,A,D>=1.
3. Check full graph extension: layer identification, reuse of labels, visible
   normalized ranks, hidden two-coordinate intervals and full length six.
   Verify that the six-bit exception condition requires fully hidden final
   coordinates, not only t=110,111 and d=2.
4. Check the common-horizon claim: at t=110,111, T_{6,0} has 28 states and
   already forces five bits. No common-length penalty is introduced.
5. Verify the seven-bit swap at (None,1,8) and (None,3,7): unchanged first
   five bits; unchanged six-bit multiset on T_{8,1}; repaired sole collision
   on T_{7,0}; 43 six-bit prefixes and 45 seven-bit labels on X.
6. Check the forced-triple lower bound and its quantifiers: under all short
   optima, X requires at least seven read bits at any record length. Thus a
   single exception under that condition must be X. This does not classify
   every possible exception in six-bit records.
7. Review the API domain, actual graph candidates, frozen records, direct
   lane evolution versus inherited jump controls, earliest/latest horizons,
   negative controls, source hashes, and the corrected preliminary checker
   condition. Check that seven-bit common lengths first increase at t=114.

The universal endpoint is still 57..61. No larger-ring sufficiency, complete
exception classification or inclusion-minimality of the obstruction is claimed.
The final release and its runs are preparation-side work. Independent scientific
verification remains open.

The user-supplied review-24 report addresses these seven points.
Its optional fixed-word clarification is included in the final paper;
the missing initial checker source is disclosed in CHECKS.txt.
See FINALIZATION.md for the scope of material received and rechecked.
