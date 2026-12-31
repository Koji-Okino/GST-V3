# GST v3.81 | Notes for the first addendum to record 95

Preprint dated 18 December 2026. DOI 10.5281/zenodo.25326831.

## Scope of the revision

The supplied summary of record 95 reported two editorial observations and no findings requiring a change to the mathematics. This file identifies the changes to check in the final preprint. It makes no claim of independent certification.

1. On page 3, before (9), Section 1 supplies coprimality of every quadratic with every prescribed sextic. Thus each denominator in (7) is nonzero at a root of the prescribed product. The shift preserves every determinant.
2. On page 4, after (13), R counts distinct real roots and U counts upward jumps. For each odd R from 1 through 55 the loop tests U from 0 through R. It checks 2 + 4 + ... + 56 = 812 pairs of counts. Balance would require 2U = R. The check uses no enumeration of ordered sign sequences. The same convention appears in PROOF_ja.md, code/moments81.py and its log.

The final text also identifies the cubic in (14), explains the sign of the even-degree form in the proof of Proposition 4, totals the formal candidates in (20), separates the global identity (22) from its use off the zeros of the pivot minor, and specifies the scaling in (23). The text after (24) states the affine chart condition for units. Section 7 distinguishes the constant solver from the two decision routines.

## Comparison points

- The display numbers (1)–(27), statements of the decision criteria and four direct references are retained. The heading cells and one row label in (20) use shorter wording in English. The three counts and the numbers of pivots are unchanged.
- The arithmetic in local81.py, one81.py, recover81.py and weighted77.py is unchanged. The parity loop in moments81.py is unchanged. The printed description of its count is more precise.
- The English PDF has the PREPRINT header. The build job and the header check use the final name and status. The deposit fields in ZENODO.md are unchanged.
- Follow README.md to reproduce the tests, compare the five logs, verify the manifest and rebuild the paper. Compare the standalone and archived PDF files directly.

## Direct dependencies in the numbered reference list

| Reference | Use in this paper |
|---|---|
| [1] v3.74, (3), Lemma 2 and (6) | Local congruences and the positive constant in the centered quartic |
| [2] v3.77, Lemma 2 and Section 2 | Signed Wronskians, orders at prescribed roots and the gcd criterion |
| [3] v3.79, Section 4, Lemma 5 and (16)–(19) | Cyclic order, common shifts, signed residues and cubic interpolation |
| [4] v3.80, Section 1, (4) and Section 7 | Constant test, completion via quadratics and the initial enumeration range |

## Limits

The 105 boundary candidates in (20) concern formal multiplicities on labelled edges. The local models and substituted Wronskians test particular steps. The existence of a global completion, sharpness of the bounds, minimality, the unfiltered six-pair question and priority remain unresolved here. Document checks compare DOI strings and link targets. They do not query a resolver or establish publication status.
