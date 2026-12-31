# Generative Structural Theory v3.184 — Exact Minimum Degrees of Monic Recurrences at Semigroup Gaps and Recovery of Five Binary Forms

Final distribution • Preprint • 2026-12-30  
Koji Okino • SD Lab LLC • ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25741540

## Results and scope

1. Pages 2–17 prove the exact product formula for every positive gap with coprime generators m > e >= 2. Formula (9) transfers the question to moments. Equations (10)–(22) construct a monic multiplier. For minimality, cancel J_n(X) before specializing in (35). The determinant can already vanish below the minimum. The fourth coefficient alone and general noncoprime minima remain separate questions.
2. Pages 18–22 prove the outside independence condition and reduce the upper bound from seven to six at IDs 17, 18, 20, 26, 27, 28 and 34. The six other paired choices retain bound seven. The upper bounds need not be attained.
3. Pages 23–26 give a necessary cycle for profile 111122332332423 at residual degree six. The eight surviving traversals reduce to one event word up to the specified symmetries. Existence remains open. The inherited list of 445 profiles is unchanged.

## Changes since research draft 01

The three theorem statements retain their mathematical conclusions. The seven updated bounds, all three output tables, and the surviving cycle are unchanged. There are 55 numbered displays, identical in paper.tex and PROOF_ja.md. In (43) and (45) the auxiliary quadratic is now denoted by Y with a plus subscript. ZENODO.md gives the metadata and seven references.

- Section 1 treats the small exponents explicitly. The bracket induction is anchored by direct checks of its first two orders in the quotient. The proof of the constant now gives the triangular covariance transformation and every diagonal norm. The cancellation lemma includes a free evaluation parameter. It explains the relation between (34) and the column of ones in the original variables.
- Page 17 derives (24) again from the finite Laguerre basis and norms in [7]. The continuation concerns a polynomial identity. No orthogonality at a negative rational parameter is assumed. Neither the determinant alone nor any finite list of examples proves minimality.
- Section 2 treats a repeated point of the coincidence divisor in its local ring. The count at most six changes from 5137 to 5144 of 5166. Equations (43) and (47) impose necessary conditions on possible sevenfold completions.
- Section 3 explains coverage of the real search and repeats the enumeration through (50) with a different starting label. Existence remains open.

This is a preprint. The internal checks and comparisons do not constitute independent peer review or an exhaustive search for prior work.

## Replay

Use a clean extraction and a trusted Python environment. The tested versions are Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6. Use normal assertions. On platforms supporting RLIMIT_AS the scripts limit the address space per process to at most 27,500,000,000 bytes. Replay uses up to two simultaneous check processes. The scripts do not require a network connection.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.184_distribution.zip
~~~

The first command verifies the manifest and the twelve checks below. The second also compares every file against the ZIP. Keep all other files outside the extraction. Run a single check with python -B code/NAME.py, using the name in the left column. The program output is checked against results/NAME.log.

| Check | Evidence |
| --- | --- |
| pairing184 | Exact quotient and socle calculations for all 222 gaps in 25 coprime pairs, including the 130 cases in [1]. Each search starts at degree zero. Also checks all 222 normalizations and both base orders for the 197 cases with r positive. A unit shift of the first multiplier fails in all 197 controls. |
| moments184 | Separate integer moment calculation. The evaluation row increases rank at the minimum but leaves it unchanged one step earlier. The earlier matrix is singular in 58 cases. Both evaluations give the same 444 rank increments. Over a quadratic extension, membership in a rational row space is tested separately on the two rational components. |
| gram184 | Polynomial recursion through weight 12, determinants for n from zero to four, divisibility of every replacement numerator through three. |
| constant184 | Leading Gram matrices directly from (32) for n = 0 through 10 with z = 0 and 3. Two exact Laguerre integrations for (h, theta, c) = (2, 1, 2) and (3, 2, 3) compare 139 moments each with the recursion from gram184.py. |
| rectangle184 | Divided differences on eight rectangles. Tests at rational inputs and finite homogeneous degrees supplement the symbolic argument. |
| records184 | Regeneration of 5166 choices and outside determinants. Checks all three new TSV tables. |
| verifyrecords184 | List ranks in a separate basis calculation, interpolation and checks against inherited rows. |
| harmonic184 | Indicators for IDs 19, 21 and 22 and the signs at four roots in the quadratic condition. |
| geometry184 | Residual edges, triangle, label residue intervals and exact level inequalities. |
| real184 | Forward and backward enumeration with full multiset comparison after the reciprocal test, then the new signs and two levels. |
| triangle184 | Rebuild the two families of (50) with S3 as anchor. Enumerate the disjoint residual edges and triangle first. Compare the signed multiset digest with real184.py in the document check. |
| documents | Source, Japanese proof, metadata, tables, logs, PDF text, numbering, links and layout. |

For a short test of the determinant and the polynomial construction run

~~~sh
python -B code/gram184.py
python -B code/constant184.py
python -B code/rectangle184.py
~~~

The finite computations in Section 1 are supplementary. The real enumeration forms part of the proof. All three enumerators use the local geometric rules in [1]. To compare the third traversal with the first two, rotate to S3. Reverse the order of the five values and negate the sign of Psi on the wrapped segment. Apply the same transformation globally if label 3 is greatest. The sign of u stays unchanged. Each digest covers the sorted multiplicities of all tuples of distinguished label, signed traversal and full allocation, using the Python representation of strings, integers, tuples and lists. The two original enumerators share the sign sampling in real184.py. The third enumerator ends after the reciprocal test. The two ways of counting changes on the cycle are compared at each tested level. The comparisons do not establish the underlying geometric rules independently.

## Data

The data directory contains byte copies of five results from [1], namely pairing183.log, five183.tsv, seven183.tsv, gap183.tsv and boundary183.tsv. The three inherited files in code are limit.py, real183.py and orders183.py. The last two supply the enumerators imported by real184.py. Their standalone entry points concern the earlier profiles and are excluded from the twelve current checks.

The following tables are in results. Use python -B code/records184.py --write in a disposable extraction to regenerate them.

| Table | Data rows | Content |
| --- | ---: | --- |
| five184.tsv | 5166 | Previous and current bounds by profile and records |
| outside184.tsv | 13 | Central split, outside splits and determinant |
| seven184.tsv | 22 | Nineteen remaining at seven and three at eight |

## Inherited proofs

The cited GST releases were replayed from their own archives. These checks are separate from the twelve checks above. The archive hashes and check counts are provided to identify the inputs. This does not reconstruct every earlier proof from first principles.

| Release | ZIP SHA-256 | Manifest | Checks |
| --- | --- | ---: | ---: |
| v3.183 | 958889bc50a39cfc0efdaf151d6c6a478bdb921fef006230e77f1658ae0919be | 41 | 12 |
| v3.176 | 01eaf6b6228d0612cada5fffb3bb32435bbc1b824465a07ed10ad533a85f51a9 | 35 | 9 |
| v3.179 | 02e77a598a82c6ad632d0b641aa94790b75399cb0eec3981cf8e6a70c24b10a6 | 40 | 11 |
| v3.177 | 88ad9bba3dc316353a9dec8982a047b7c0d32e513c929d9ffc2b9ef6883dce85 | 37 | 10 |

Total 153 digests and 42 successful checks across four releases.

## PDF build

Copy paper.tex into clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798588800, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run twice

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.184_EN paper.tex
~~~

Run either comparison below from the ZIP extraction. Both check all pages for identical extracted text, URI targets, link locations and RGB pixels at 100 and 200 dpi. The second also checks the original build hash. For binary reproducibility use pdfTeX 1.40.26 with matching packages and fonts. Other environments, including pdfTeX 1.40.25, can produce a different hash even if page contents match. The content comparison is available without --strict.

~~~sh
python -B code/documents.py ../A/GST_v3.184_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.184_EN.pdf ../B/GST_v3.184_EN.pdf
~~~

The standalone PDF and the PDF in this archive have identical bytes. For distribution verification use the stored copy digest in SHA256SUMS.txt. The original build digest is for --strict only. The stored PDF carries C2PA provenance metadata.

| PDF | SHA-256 |
| --- | --- |
| Original two-pass build | 375dbae0bb5064bc7e323b0c0aa093e37c7c7cfbad87e0c519142c8b17544716 |
| Stored copy | e28007cacaecee79df87e3106a3c0257fb860dc322924fdf60cb71f3ab5edd6d |
