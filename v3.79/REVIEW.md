# GST v3.79 — Preprint

DOI 10.5281/zenodo.25326555 · 18 December 2026

## Review record 93 · Addendum 01 checklist

The English and Japanese texts incorporate both clarifications. The two theorem statements, all 29 numbered displays, the decision and recovery algorithms and the deposit fields agree with research draft 01. In the English PDF, only pages 7 and 12 have changes to the body text. The header now reads PREPRINT throughout.

### R1 · Lemma 4, page 7, after (15)

The deletion degrees are (1, 1, 2, 0) in edge order 12, 13, 23, 45. Since a positive Vₑ requires a positive fₑ, the equality f₄₅ = 0 gives V₄₅ = 0 and H₄ = h₄₅ = 0. The new text spells out the three uses of this fact.

1. Edge 23 has no real root, so V₂₃ is even. The bound 14 + h₂₃ ≤ 20 − 2g gives V₂₃ = 0. Thus V∗ = V₁₂ + V₁₃ and h₁₂ + h₁₃ = 2 + 2V∗.
2. Equation (15) gives X₂ = 8 − V∗ + h₁₃ and X₃ = 8 − V∗ + h₁₂. The bounds (13) give h₁₂, h₁₃ ≤ 2 + V∗ − g. Equality in the sum forces g = 1 and h₁₂ = h₁₃ = 1 + V∗.
3. Now X₁ = 10 − V∗ and X₄ = 6 + V∗. Their upper bounds give 1 ≤ V∗ ≤ 3. Parity gives V∗ = 2, hence V₁₂ = V₁₃ = 1 as in (14).

The equality X₁ + X₄ = 14 + h₂₃ holds even before using H₄ = 0, since those terms cancel.

### R2 · Proposition 7, page 12, around (27)–(28)

One zero entry forces a second by (27) because a quartic divisible by a nonzero sextic is zero. On three remaining labels a, b, c, a syzygy is proportional over the fraction field to (P_bc, P_ca, P_ab). A denominator in lowest terms must divide all three entries. Their gcd is one, so there is no nonzero polynomial syzygy of degree below twelve with that support. Each entry of a nonzero solution is therefore a nonzero polynomial. After (28), the same support argument applies in degree eight. Division by the chosen component is now justified, and the resulting degree-zero ratio belongs to the rational function field.

### File comparison

The reference input for this comparison is the draft ZIP with SHA-256 `9474dc520ac772371756a504f10117916ea90befd78f2635844fba4cce40ea7f`. Its PDF digest is `1b9f2b8c5c627798ab5426f0a20662487d65044afdcb211f6965b54f17b79e51`.

Only `doc79.py` and `rebuild.py` changed among the Python files. They now check the preprint header and use the release filename. All five standard-output logs reproduce the draft results. The two build logs, PDF comparison record, extraction log and manifest refer to the preprint. See the README for the reproducible manifest check.

### Reconstructing the draft payload cited in record 93

The intermediate ZIP mentioned in the draft extraction log can be reconstructed from the supplied draft archive. We obtained 262,302 bytes with SHA-256 `b6e4c8717192f0ee099d9b528b1252f4e0e2f1d00aeb3b45a2e66c48ef8f236a`. The reconstructed manifest and all 24 listed files match. This comparison establishes reproducibility of the recorded digest. It does not require a separately retained copy of that intermediate ZIP.

For this optional comparison, run the following Python code in a directory containing the original draft ZIP with the filename shown below. It removes the extraction log and its manifest entry in memory, keeps the original entry order and metadata, and uses DEFLATE level 9. Compressed bytes can depend on the compression library.

```python
from copy import copy
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
limit = min(n for n in (soft, hard, 27_500_000_000) if n >= 0)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))
draft = Path("GST_v3.79_research_draft_01.zip")
assert sha256(draft.read_bytes()).hexdigest() == "9474dc520ac772371756a504f10117916ea90befd78f2635844fba4cce40ea7f"
out = BytesIO()
with ZipFile(draft) as src, ZipFile(out, "w") as dst:
    for info in src.infolist():
        if info.filename == "results/roundtrip.log":
            continue
        data = src.read(info)
        if info.filename == "SHA256SUMS.txt":
            data = b"".join(s for s in data.splitlines(True)
                            if not s.endswith(b"  results/roundtrip.log\n"))
            assert sha256(data).hexdigest() == "af3d993aeb8968552717f69ecf54729162283f2bda358ce6d9a75f70549ce940"
        dst.writestr(copy(info), data, compress_type=ZIP_DEFLATED, compresslevel=9)
assert len(out.getvalue()) == 262302
assert sha256(out.getvalue()).hexdigest() == "b6e4c8717192f0ee099d9b528b1252f4e0e2f1d00aeb3b45a2e66c48ef8f236a"
with ZipFile(out) as restored:
    checks = restored.read("SHA256SUMS.txt").decode().splitlines()
    assert len(checks) == 24 and restored.testzip() is None
    for line in checks:
        expected, path = line.split("  ", 1)
        assert sha256(restored.read(path)).hexdigest() == expected
print("Draft payload reproduced. All 24 checksums match.")
```

## Ten checks for the preprint

1. **Input and equivalences, (1)–(6).** Check the precise dependencies on v3.74, v3.76, v3.77 and v3.78, the skew constants and Wronskian signs, the definition of completion, the polar formula, repeated roots, and the implication from zero discriminant to the unique completion line.
2. **The input statistic, (7)–(9).** Check the maximum of truncated orders, the bound twice the degree of M at most 50, regularity of the polar quantities, independence of the chosen pair and the degree of the scalar. Check the divisor M in the nonzero case.
3. **Zero scalar, (10)–(11).** Check the sign of the C row, polynomiality of both factors, division by F including a partially deleted root, the two opposite classes at retained roots and the implication that D/M divides L.
4. **Four omitted edges, (12)–(15).** Verify the individual degree bounds for x and the other factor, the role of conjugation and real cyclic order, all six graph types, the triangle with a pendant edge and the exceptional list with g equal to one. Check the difference between necessary integer lists and realizable data.
5. **All centers, (16)–(20).** Verify the factor G in the cubic, finite-node residues, two poles of possibly different orders, three poles, signs at infinity and the degree allowed for simultaneous shifts. Check that the five identities use the same edge values.
6. **The complete bipartite case, (21).** Verify the signs and right side, integral contributions after shifting at fully deleted points, and the exceptional double roots on the two partially deleted edges. Check both contradictions.
7. **The constant after removing G, (22)–(23).** Verify the companion forms and their degrees, the two opposite nonzero values at every omitted root, and both branches of Theorem 1. Distinguish the raw dimension bound from the exact decision with the extra row.
8. **Five pairs, (24)–(26).** Verify the row counts, allowed evaluation points and the boundary values of m. Check the common divisor conditions, the two families of 30 and 60 choices and the additional zero-kernel conclusion for g equal to three.
9. **Two congruences, (27)–(29).** Check the within-triple congruence in the prior paper, support on three labels, homogeneous degree comparisons and the exact multiplier space. Distinguish proportionality over the rational function field from dimension over the rationals.
10. **Text, code and scope.** Compare the English and Japanese proofs, references, registration fields, matrix dimensions, program inputs, scalar rows, recovery, log replay, PDF builds and manifests. Identify any unproved assertion of necessity, existence, optimality or priority. The 195 remaining six-pair cases are open for congruences alone.
