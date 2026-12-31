# Generative Structural Theory v3.81

**Two Wronskians and a Lower Bound of 56 Roots for Degree-Thirty Completion**

Preprint · 18 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25326831

## Reading guide

Start with page 1 of the English PDF for the decision rule and the example of a split. Sections 2–3 prove the root bounds, Section 4 selects a pivot, Section 5 proves the gcd rule and recovers the five forms, and Section 6 gives the one-Wronskian variant. Section 7 records the conventions at infinity. The code uses exact coefficients.

| File | Purpose |
|---|---|
| GST_v3.81_EN.pdf | Ten-page English manuscript |
| paper.tex | Full source, including the figure |
| PROOF_ja.md | Japanese proofs with corresponding display numbers |
| ZENODO.md | Deposit fields and four direct references |
| REVIEW.md | Revision notes and comparison points for the first addendum to record 95 |
| code/ | Decision, reconstruction, checks and build utilities |
| results/ | Five check outputs, two build logs, PDF evidence and extraction log |
| SHA256SUMS.txt | Digests for every other file |

Theorem 1 uses the normalized constant test, elementary gcds to check root counts and select the pivot, then two residual Wronskians and the conditions in (3). It eliminates the extra sextic remainder of v3.80. Theorem 7 uses one residual Wronskian and two congruences. Real-root isolation is optional. The results do not establish existence of a global completion, sharpness of the bounds or minimality of either procedure.

## Exact inputs and outputs

Use Python 3.10 or later on Linux or WSL. Each program limits its own address space to at most 27,500,000,000 bytes. The five check programs were run sequentially with Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6 (MuPDF 1.26.11). The arithmetic routines require SymPy. PyMuPDF is used only in document checks. Do not enable Python optimization when running the checks. Use trusted in-memory inputs.

Choose rational projective coordinates with all ten sextics of degree six in x = X/Y. If any degree drops, first move infinity away from the input roots and apply the same substitution to all forms. The dictionary b has one key (i,j) for each of the ten increasing pairs from 1 through 5. Values are exact rational expressions in the symbol x imported below, or univariate SymPy Poly objects over QQ or ZZ. Floats are invalid. The sextics must be pairwise coprime. Run from the package root with the code directory on the module search path.

```python
import sys
sys.path.insert(0, "code")
from recover81 import x, constants81, recover81
from local81 import pair81
from one81 import one81

# Rejection control with ten coprime sextics and inconsistent constants.
from itertools import combinations
edges = list(combinations(range(1, 6), 2))
b = {e: x**6-n for n, e in enumerate(edges, 1)}
assert constants81(b) is None
assert recover81(b) is None
assert recover81(b, single=True) is None
```

For other inputs call recover81(b) for Theorem 1, or recover81(b, single=True) for Theorem 7. Each includes the constant test. The result is None on rejection or (a,F) on acceptance. Each dictionary has keys 1 through 5. Homogenize its entries to degree 2 or 30 respectively. F[1] is zero. The common scale may differ between methods. Invalid mathematical inputs raise ValueError.

The constant solver first uses quadruples 1234 and 1235. For each k in {4,5}, the two polynomial coefficients of c[3,k] and c[2,k] in (4) are independent because they are coprime products of positive degree. Two independent coefficient positions determine the proposed constants. The full equations are checked. Quadruple 1245 determines c[4,5]. All five identities and nonvanishing are checked before returning a solution.

After c = constants81(b) succeeds, pair81(b,c) and one81(b,c) each return None or (i,j,u,v). The lower-level routines assume normalized c and verify the Plücker identities. The Boolean wrappers are local_test81 and one_test81. The default pivot is the first eligible increasing pair. To specify a pivot use pair=(i,j). In single mode, selected=(e1,e2) chooses two different increasing pairs from the pivot block. The default uses the pivot and the first disjoint edge. Both tests account for homogeneous factors at infinity. The function recover81(b,c) also checks normalization, exact division, all ten plane identities on increasing triples and all ten differences.

## Replaying the evidence

From a fresh extraction, run the following commands sequentially in a POSIX shell. Use a new output directory for the builds.

```sh
set -eu
sha256sum -c SHA256SUMS.txt
out=$(mktemp -d)
for name in local81 one81 moments81 recover81 doc81
do
    python3 -B "code/$name.py" > "$out/$name.log"
    cmp "$out/$name.log" "results/$name.log"
done
python3 -B code/pdf_check.py
python3 -B code/rebuild.py "$out/build"
python3 -B code/pdf_check.py "$out/build"
```

- local81 enumerates multiplicity vectors, counts pivots and tests signed rows and homogeneous gcds. It uses weighted77 for common arithmetic and an earlier reference implementation.
- one81 checks the two six-row blocks on all 60 pivot and modulus choices, including synthetic rank-five planes and the number of Wronskian evaluations.
- moments81 uses exact Gaussian rationals for interpolation and moment tests. For the parity check at 55 distinct roots, the program tests 812 pairs (R,U), where R is the odd number of distinct real roots and U counts upward jumps from 0 through R. It also checks the positivity argument separately.
- recover81 checks the constant solver, reconstruction, local order removal, residue sums and the centered quartic. Its positive tests use synthetic minors.
- doc81 compares 27 tagged displays after normalizing spacing, notation and text commands. It also checks field and reference order, PDF metadata, headers, six link targets and font embedding. It does not assess prose equivalence or resolve external links.

The substituted rows, local models and synthetic planes isolate parts of the proofs. No positive end-to-end example is claimed. The extraction log covers a preliminary archive with its own manifest, before the log was added and the manifest regenerated. SHA256SUMS.txt covers the final contents other than itself.

## PDF reproducibility

The two builds use pdfLaTeX with a fixed epoch and two passes each. This edition used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). Required packages appear in the preamble of paper.tex. Different TeX installations, fonts or renderer versions can change byte or pixel digests. The two clean builds were byte-identical. The distributed PDF was read back from storage and differs in bytes from those builds. Extracted text and RGB pixels at 100 dpi matched on all ten pages. The same retrieved PDF is included here.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Distributed | 221007 | 16b5593162a61559939b5f9a82d31c4304be475ecf64cc17abc3eae8b3c4124b |
| TeX builds A and B | 181728 | 28247dbdd139ad449d247be14ee8c7b68ff4a7d0c9cd8d0682e0322d16f2137a |

The per-page digests and build-log digests are in results/pdf_check.json. With a build directory supplied, pdf_check.py checks the fresh builds against each other, the archived TeX digest and the page data for the distributed PDF.
