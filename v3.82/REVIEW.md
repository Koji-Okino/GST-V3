# GST v3.82 · Verification notes

19 December 2026 · DOI 10.5281/zenodo.25327115

## The correction at a simple root

Review record 96 identified an error in the first draft. Section 7 now uses the exact order of the outside difference. For an edge ij and two outside labels k and l, the difference of their f values has order r−1 after multiplication by A/2, where r is the root multiplicity. At a simple root the resulting difference of K values is nonzero. The proof allows all outside sign choices.

## Review record 97 and the preprint

The follow-up on the second draft reported no further discrepancy. It suggested making the implication about U ends explicit and checking the printed pages in reference [3]. The preprint retains the equation numbers and the three mathematical check programs from that draft.

- Section 8 now explains the implication immediately before the table in both languages. The two ends of an arc lead to the same middle, even if this is a single point. Exactly the U ends lead to five equal signs there. Hence an arc with one U end has two. The opposite sides of a single pole follow a different rule.
- Section 2 cites Elsenhans and Jahnel [3] by printed page. Page 90, Section 3.2, item 4 and the following sentence give the complete intersection and ADE resolution statements. Page 91, Section 3.5 gives the range of geometric Picard ranks. The local analysis for this particular surface is in the paper.
- Sections 9 and 10 distinguish the conclusion for degree thirty from the numerical possibility at degree 36. This paper gives no existence decision for the latter.

## Six points in the argument

1. **Outside signs.** The nonzero value at a simple root follows from (11), (13) and (16). The symbolic check covers multiplicities one through six.
2. **Zero count.** In (18) each pole contributes its number of M ends plus the multiplicities of outside numerator zeros at the pole. The open segments attached to M ends are disjoint. A terminal zero can serve at most two ends, while four vanishing functions there would use at least four zeros. The projective count includes infinity.
3. **Pole types at equality.** A simple outside zero forces S on both sides. Otherwise the ends at a pole are U and M or S and M. Thus every pole has at most one U end.
4. **Arc types at equality.** Lemma 5 applies to MM, MS, SM and SS. Each has a fixed isolated sign in the middle. All zeros of A on this arc come from one quadratic. Their total order is odd and at most two.
5. **The count before alternation.** At least five arcs are other than UU. Two of these arcs cannot use the same quadratic because (21) would contradict its residue sum in (14). This gives at most five such arcs. Only then does the exact count force alternation.
6. **The same five roots.** Equation (23) sums over exactly the five roots on MM arcs provided by Lemma 5. Their residues sum to −90, which is outside (−20, −5). The five other roots need not be distributed one per UU arc.

## Reproduction and scope

See README.md for the commands, sizes and digests. The finite tests check the intersection data, signs, arc types and local formulas. The document test compares displays and bibliographic fields. The build checks compare the stored PDF with two fresh TeX outputs. Review and reproduction do not independently certify the global mathematical argument or establish publication of a DOI record.
