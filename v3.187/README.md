# Generative Structural Theory v3.187 — The Fourth Laurent Coefficient at Semigroup Gaps and Generators of Multiplier Ideals

Final distribution • Preprint • 2026-12-30  
Koji Okino • SD Lab LLC • ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25757846

## Scope

Theorem 1 gives the fourth-coefficient criterion in characteristic zero, with m > e >= 5 and q a positive semigroup gap above m. Sections 1 and 2 include an exact computer-assisted proof. The finite sample of 1000 quotient calculations is a separate check. Theorems 2 and 3 describe minimal homogeneous generators at the stated coprime gaps, including gaps below m. The free resolution in Theorem 2 concerns the pure case. Theorem 4 excludes eight profiles. The 422 remaining profiles are candidates and include 72 at residual degree eight.

The English PDF has 17 pages. The TeX source is paper.tex. The Japanese proof is PROOF_ja.md (496 lines, 39 numbered displays). A check of the published inputs is distinct from a new proof of their mathematical results. Independent peer review and a comprehensive comparison with prior work are outstanding.

## Changes since research draft 01

All four theorem statements, the classification counts, the three TSV files and ZENODO.md retain the draft results. Among the 39 numbered displays only (22) changes notation. The generating polynomial is now E_M(z), separate from the determinant D. The English and Japanese texts specify the quotient in (4), set A = i + 1 and B = j + 1 before enumerating 158 triples, and explain why each exponential term in (12) vanishes against a multiplier.

The proof of (27) uses derivatives to give a direct containment for every p, including zero. Complete intersection duality gives equality. This argument does not use Theorem 1. Section 4 spells out the divergence identity and the example of dimension 37. Section 5 explains the sign at the end of a half turn. A contradiction at one level suffices to reject a walk. The experiment at a second level is needed only for four walks in row 25. The status column in the exclusion table comes from the historical input. Membership in excluded187.tsv records exclusion here.

## Replay

Use a clean extraction and run without optimization. Tested under Linux with CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6. Use those versions for the closest reproduction. All arithmetic used for the proofs is exact. The scripts require no network service and write no files in the tree on replay.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.187_distribution.zip
~~~

The second invocation additionally compares every extracted byte with the ZIP. SHA256SUMS.txt lists 39 files, excluding itself. There are 40 files altogether. Extra files in the extraction will fail the manifest check. The driver compares standard output to all fourteen logs. The large determinant jobs may take several minutes. Each command below can also be run separately. Compare its standard output with the matching file under results/.

~~~sh
python -B code/wronskian187.py
python -B code/generic187.py
python -B code/small187.py
python -B code/low187.py
python -B code/fixed187.py
python -B code/nodecheck187.py
python -B code/checkrank187.py
python -B code/direct187.py
python -B code/gcombined187.py
python -B code/resolution187.py
python -B code/boundary187.py
python -B code/reverse187.py
python -B code/levelcheck187.py
python -B code/documents.py
~~~

The driver launches up to three checks concurrently. Only fixed187 and checkrank187 launch workers, four each. On systems with RLIMIT_AS, limit.py applies a soft address space limit of 1,500,000,000 bytes per Python process or the existing lower limit. This leaves room within a 27,500,000,000 byte budget for the driver, three checks, eight workers and helper processes on the tested platform. This is a per-process setting. It does not measure aggregate memory or enforce a machine-wide limit. On other systems, use operating system controls as appropriate.

## Proof calculations

| Program | Purpose |
|---|---|
| wronskian187 | Constructs the three differential rows, performs Newton substitutions, checks (9), eliminates the scalars in (10) and checks the 158 small triples with minimum degree at least 15. |
| generic187 | Checks the 26 independent monomials in each of two node models by integer interpolation, polynomial division and a resultant. In this script r denotes the auxiliary weight rho of (15). |
| small187 | Uses (17) and the coefficient products for 413 triples, with ranks certified modulo 1000000007. One further triple is checked by direct rational elimination. It reads the symbolic construction in wronskian187.py. |
| low187 | Computes 17 small three-row determinants over Z[m] from (19), adapted from pure186.py. Twelve enter the main list and the other five are redundant checks. |
| fixed187 | Constructs the 220 rows of (21) with m indeterminate. A modular sample only chooses a minor. Forward differences interpolate its determinant over the integers with an explicit degree bound. The value at 211 is checked separately. Row and column gcd factors are retained. The log lists e, i, j, method, multiplication degree, reduced determinant degree, maximum removed factor degree and all integer roots from 15 on. For the pure test there is no removal. See also wronskian187.py and low187.py. |
| boundary187 | Forward traversal of the eight specified rows, indexing the 26 degree-15 rows with E = 8 from one. Recomputes residual edges from splits. |
| reverse187 | Reverse traversal using comparison bits, full residues and the same local hypotheses. Checks the three output tables against the input and the exclusion list. |

## Additional verification in the final distribution

| Program | Calculation and scope |
|---|---|
| nodecheck187 | Reconstructs both minors from logarithmic coefficients. Bareiss elimination computes them directly over polynomial rings. After substituting in (16), the two polynomials have degrees (16,16) and (16,22) in (t,M). A 32 by 32 Sylvester determinant has degree at most 16(16+22) = 608 in M. The script interpolates from 609 integer values with the formal degrees fixed. Removing the nine integer roots with their multiplicities leaves a degree 369 polynomial with no root modulo 97. |
| checkrank187 | Uses the largest part in (12), groups repeated indices and constructs all product rows without compression. Recounts the 414 triples by q, uses a differential recursion for the rational test, and repeats the finite ranks modulo 1000000009. For the 220 families, checks the index set against (18), uses a triangular column change for (19), selects rows by exact rank at 211, and uses Lagrange interpolation on a disjoint grid with a product tree for the other 208 entries. It compares degrees, maximum removed factor degrees and all integer roots from 15 with fixed187.log. The test shares the scaled D coefficients with fixed187.py. Strict translated signs certify the tail where available. Otherwise exact integer roots are extracted. |
| resolution187 | Builds rational matrices for (31) in seven examples in the presentation of Section 3. Checks consecutive compositions, exactness at 321 positive bidegrees, and Hilbert coefficients. The two cases with p = 0 reach homological degree eight. The filtration proves the general result. |
| levelcheck187 | Independently enumerates edge multiplicities and traverses orders encoded by strings. Uses an auxiliary product for the denominator signs and computes the excess above D. At the first level 484 walks need D+2 changes and 210 need D+4. Four require D, then D+2 at the second level. |

These alternative implementations share mathematical hypotheses with the main calculations. Several also use the same arithmetic library. None replaces external peer review.

## Supplementary checks

| Program | Purpose |
|---|---|
| direct187 | Tests the criterion by rational homogeneous reduction, adapted from quotient186.py. The range 5 <= e <= 14, e < m < q <= 26 contains 1000 gaps. |
| gcombined187 | Checks Hilbert coefficients and minimal generators in the centered ring for 30 pure and nine mixed examples. Also tests the first syzygies in the pure case. No computational assertion on the full resolution is needed. |
| documents | Checks the metadata, 39 bilingual equations, tables, totals, PDF layout, links and hashes. |

To regenerate the three tables separately, name a destination outside this tree.

~~~sh
python -B code/boundary187.py --out ../regenerated187
~~~

## Inherited input

data/gap186.tsv is byte-identical to results/gap186.tsv in [1]. The profile column is a string including leading zeros. Edges are listed in lexicographic order. The status field is inherited. Full references are in ZENODO.md. The three cited releases were replayed separately (14, 12 and 12 checks in citation order). SHA-256 of the three source ZIP archives follows in citation order.

~~~text
31dbd4b534f9ef2c24e178a2117cb3a1e52435beb579416e3a87df28844c0496  GST_v3.186_distribution.zip
d40eb8f4ee04ea5340c35f2fab814b0c8e2a54b3eafefae47150799dc3bb484d  GST_v3.184_distribution.zip
958889bc50a39cfc0efdaf151d6c6a478bdb921fef006230e77f1658ae0919be  GST_v3.183_distribution.zip
~~~

## English PDF

Use pdfLaTeX with the packages listed in paper.tex, including the Palatino fonts. Copy paper.tex into two clean directories ../A and ../B, outside the extraction tree.

~~~sh
export TZ=UTC SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1
for folder in ../A ../B
do
  mkdir -p "$folder"
  cp paper.tex "$folder/"
  (cd "$folder" && for pass in 1 2
  do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.187_EN paper.tex || exit 1
  done)
done
python -B code/documents.py ../A/GST_v3.187_EN.pdf ../B/GST_v3.187_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.187_EN.pdf ../B/GST_v3.187_EN.pdf
~~~

Both comparisons check text, external link targets and positions, and rendered RGB at 100 and 200 dpi on every page. The second additionally requires the exact original build digest. Use --strict only with matching pdfTeX 1.40.26, formats, packages and fonts. Other environments including pdfTeX 1.40.25 may yield different bytes even when all page comparisons pass. The archive contains the stored PDF with C2PA provenance metadata, identical to the standalone distribution copy. Use its distribution hash when checking downloads.

~~~text
867669184a022df9cd3092f501e815607019cadcc6d4dc2c4d1483513d76356d  original build
98ca2e6292e97786808dab04ef87574f815e2cdf1b28810d2a1dc6e45e06ddc1  distribution PDF
~~~
