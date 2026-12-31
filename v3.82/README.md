# Generative Structural Theory v3.82

**No Degree-Thirty Completion for Five Binary Forms**

Preprint · 19 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25327115

## Main result

For five distinct rational binary forms as on page 1, the equality in Theorem 1 requires a common degree divisible by six and at least 36. The argument excludes degree thirty. It leaves existence in degree 36 undecided. The paper makes no claim about unrestricted integer configurations or priority.

## Reading the argument

| Pages | Argument |
|---|---|
| 1–5 | The constant identities yield at least ten real roots of odd order. The lower bound uses the intersection pairing on a K3 surface. |
| 6–8 | Under completion, two residue systems determine the signs of five functions. Counting their zeros gives an upper bound of ten minus twice the multiplicity excess. |
| 9 | Lemma 5 applies to MM, MS, SM and SS. These four local possibilities remain until the count on the circle. |
| 10–11 | The individual sums force alternation. Five residues would sum to a number in (−20, −5) and also to −90. |
| 12 | The degree consequence uses GST v3.70. The table separates the finite checks from the geometric and analytic arguments. |

## Contents

- `GST_v3.82_EN.pdf` is the English manuscript. The standalone copy and the archived copy have the same bytes.
- `paper.tex` contains the source and both diagrams. `PROOF_ja.md` presents the proof in Japanese with matching equation numbers.
- `ZENODO.md` contains the proposed deposit fields. `REVIEW.md` records the correction at a simple root, the changes after review and the scope of the checks.
- `code/` contains four checks and two utilities for typesetting and comparison. The corresponding evidence is in `results/`.
- `SHA256SUMS.txt` lists every file except itself. `results/roundtrip.log` describes a preliminary archive with its own manifest before this log was inserted and the manifest regenerated. The final ZIP has a separate digest.

## Reproducing the checks

Run the commands from the extracted directory under Linux or WSL. This run used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 with MuPDF 1.26.11, and pdfTeX 1.40.26 from TeX Live 2025/dev on Debian. Use Python with assertions enabled. The scripts apply a process address-space ceiling of 27,500,000,000 bytes, preserving any lower limit. Run them sequentially.

```sh
set -eu
sha256sum -c SHA256SUMS.txt
out=$(mktemp -d)
for name in lattice82 arcs82 residue82 doc82
do
    python3 -B "code/$name.py" > "$out/$name.log"
    cmp "results/$name.log" "$out/$name.log"
done
python3 -B code/pdf_check.py
python3 -B code/rebuild.py "$out/builds"
python3 -B code/pdf_check.py "$out/builds"
```

The last two commands require pdfLaTeX with the packages in the preamble, including mathpazo, helvet, courier, microtype, TikZ and bookmark. The build utility fixes the time settings and runs two passes in each of two fresh directories. The comparison utility checks the recorded hashes exactly. Different font, TeX or renderer versions can change these hashes. This build used a locally generated pdflatex format and a Type 1 font map for the standard fonts, AMS symbols and Pazo. The epstopdf warning that shell escape is disabled is expected. Both figures are drawn by TikZ.

## Scope of the checks

- `lattice82.py` works over the Gaussian rationals. It enumerates smooth intersections and tangent directions at nodes, computes the intersection matrix and tests all 1,024 remaining binary choices for the residues of the signed intersection numbers modulo four. The geometric identification of the resolution, adjunction, the rank bound and the local intersection multiplicities require the arguments in Sections 2–4.
- `arcs82.py` checks the count of 105 formal boundary profiles, the numerical zero budget, endpoint signs and possible flips on one arc. The 160 trials with no outside zero and 480 with one simple outside zero let all outside signs vary. Orders above one already violate equality. The 12,544 arc trials count choices of end signs and indicated flip labels. Locally the counts are UU 2, MM 160, MS 40, SM 40 and SS 10. One check uses 1,024 binary words. A second calculation composes ordered end types around ten indexed arcs, imposing the local pole and arc rules. It gives 154,451 cycles before applying the bound of five arcs with a single isolated sign, and two after it. The cycles record types only. No actual sextics or globally consistent assignments of signs and labels are counted. The script also checks the positive even degree profiles for degrees 30 and 36.
- `residue82.py` checks the outside order for multiplicities one through six, divided differences, symbolic residues, Laurent coefficients, the interval in (21) and the sum in (23). Two test denominators illustrate the zero residue sum for degree at most eight. Their degree-nine controls have sum one.
- `doc82.py` compares the outside order formula and the numbered displays after expanding selected notation and removing prose in text commands. It checks the two-U-end statement, citation pages, deposit fields, reference strings, PDF metadata, link destinations, bookmarks, running heads and embedded fonts. It does not test whether online records have been published.

These checks support the written argument. They provide neither an independent proof of nonexistence nor a search through sextic coefficients.

## PDF provenance

| Copy | Bytes | SHA-256 |
|---|---:|---|
| Distributed | 233959 | 7f3b852dcf6261eac3833f01efbd62407799a5ebdba94745c17c43b7c54f9251 |
| TeX builds A and B | 192986 | dd87054f0c22b6d823b858c5746606669f78e9e00cfb815f6c553c8c100726f2 |

The two clean builds were byte-identical. The distributed PDF was read back after storage, which changed its byte representation. The extracted text and rendered RGB pixels at 100 dpi agree on all twelve pages. The page digests, renderer versions, source digest and build log digests are in `results/pdf_check.json`.
