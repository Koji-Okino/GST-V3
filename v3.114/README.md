# Generative Structural Theory v3.114

**Two Classes of Stationary Roots for Five Binary Forms of Degree Nine**  
Koji Okino · SD Lab LLC · Preprint · 22 December 2026  
DOI 10.5281/zenodo.25476445

## Results and scope

Assume (1) and transcendence degree one for the normalized coefficients. Theorem 1 proves that all four roots on I and L move. Six of the 46 signed rows in v3.113 are excluded for either movement count. At exactly fifteen moving roots, the extra stationary root must lie on A, B, N or O. Four vectors in two reflection classes and 104 pairs of a vector and a signed row pass these tests. Propositions 2 and 3 give further local conditions. Whether any candidate occurs remains open.

Theorem 4 requires no transcendence hypothesis. Three boundary threefolds of degree two and transverse length two lower B to 16,200. The bound of 72,900 on the full normalized labelled real set requires finiteness.

## Reading the archive

- GST_v3.114_EN.pdf contains the English paper in 28 pages. The source is paper.tex. PROOF_ja.md contains the Japanese proof with the same 59 numbered displays in eight sections.
- ZENODO.md contains the registration metadata. REVIEW.md describes the findings in record 129, the correction to (43) and the checks added for this release.
- The code, data and results directories supply the calculations, certificates and reference outputs. SHA256SUMS.txt covers every other file.
- Reference [1] is the final v3.113 archive. The graph and algebraic data inherited from [1] and [2] are listed with their archive hashes in data/source_sha256.txt. The arguments relying on those papers are identified in the text.

## Offline replay

Extract the archive intact and run from its root with an unoptimized Python interpreter. The reference environment was Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6. The limit on address space is 27,500,000,000 bytes where RLIMIT_AS is available. On other systems apply the equivalent limit externally. Run the calculations sequentially.

~~~sh
python -B code/manifest.py ../GST_v3.114_distribution.zip
python -B code/replay.py
python -B code/pdf_check.py
~~~

The ZIP argument is optional. It adds a byte comparison for every archive member. A single optional argument to replay.py is a directory containing both GST_v3.113_distribution.zip and GST_v3.112_distribution.zip. It adds the two archive digest checks and direct comparisons of eleven inherited files. Without this argument their local hashes are verified. No earlier ZIP is required for the new computations.

| Program under code/ | Check |
|---|---|
| stationary.py | Build the graph for stationary L. Enumerate multiplicities at zero. Run the three ideals and verify the four first-order relations and elimination. |
| Npole.py | Rebuild the graph with the five zero conditions of Proposition 2 and classify all 62 tuples. Check three common neighborhoods and the four columns used in (43). |
| uniform114.py | Check the projected ranks, three cones and multiplicity tests of Proposition 3. Print the seven primitive rays at infinity in order. |
| templates114.py | Imported by Npole.py and uniform114.py. Check degree requirements for all 55 and 18 applications of the earlier identities. |
| reductions.py | Expand the five inherited polynomial identities and compute the rational bases used in Section 6. |
| orders114.py | Reconstruct the signed constraints and check the 83 new certificates, including mutation and deletion controls. |
| sign114.py | Test the sign implications for the four affine cofactors using no cubic sign lists. |
| count114.py | Recount the excluded rows, retained vectors, pair counts and numeric bounds. |
| extra114.py | Check the boundary gcd calculations, rational parametrizations, differential relations, minors and quadratic coefficients. |
| supplement.py | Compute all 2,048 row spans using null spaces. Reconstruct the ten boundary equations and check the transverse calculation with left and right null vectors. |
| documents.py | Check section counts, the text of every numbered display, DOI, references and metadata. |

Replay checks the exit status before matching each of ten logs. It uses a temporary working directory. Symbolic output and PDF rendering may depend on library versions. If a comparison fails, run the named program directly. None of these arithmetic verifiers requires a numerical optimization package.

## PDF reproduction

The reference build used pdfTeX 1.40.26 and LaTeX2e 2024-11-01 patch level 2. With pdfLaTeX and the packages in paper.tex installed, choose an unused directory for the builds.

~~~sh
python -B code/rebuild.py ../build114
python -B code/pdf_check.py ../build114
~~~

The build script sets the clock variables and makes two independent two-pass builds with shell escape disabled. The PDF checker verifies their digests against the archived logs. It compares the text and RGB rendering at 100 dpi on each page to the distributed PDF. The stored PDF has different internal bytes from the native build. The copy in the ZIP is the standalone distributed PDF. The reference build digests and per-page comparisons are in results/pdf_check.json.
