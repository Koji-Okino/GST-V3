# GST v3.127 · Preprint

24 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25560016

The English preprint `GST_v3.127_EN.pdf` has 17 pages, six sections, four theorems and 47 numbered displays. Its source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for the bibliographic record and `REVIEW.md` for the scope of verification.

The real calculation excludes order 30. The six remaining orders in data/remaining127.json are candidates. A complex scale fiber has length at most two if u² = v² or if x = y. With constant h, proportional endpoint pairs also give length at most two. The existence of a real realization and the existence of any length-three complex fiber remain open.

## Reproduction

Use a fresh extraction. Keep all generated files outside it. Run one command at a time from the extracted root, using Python without optimization. The -B option prevents writes of bytecode to the tree.

~~~sh
python3 -B code/manifest.py ../GST_v3.127_distribution.zip
python3 -B code/replay.py
python3 -B code/documents.py ../GST_v3.126_distribution.zip
python3 -B code/rebuild.py ../new-build
python3 -B code/pdf_check.py ../new-build
~~~

The first command checks 62 digests and compares all 63 archive members with the extracted files. Omit its argument to check just the extracted tree.

The second command runs 20 programs and compares their outputs with the archived logs, allowing conversion between LF and CRLF. It runs the 15 standard checks first, then the five supplementary checks listed below. The options `--standard` and `--supplement` run the two groups separately. The option `--quick` runs 14 standard checks, omitting the integer reconstruction by minors127.py and all supplements. It still checks the gcd of the stored integer minors.

Only the third command requires the previous ZIP. It checks the archive digest and compares eight Python files, two data files and two logs. The final commands run two clean builds of two passes each and compare them with the archived TeX output digest and the distributed PDF. The two builds must be byte-identical. The distributed file includes embedded provenance data and has its own digest. If a different TeX version changes the TeX output digest, the following command still requires identical extracted text and RGB pixels on all 17 pages.

~~~sh
python3 -B code/pdf_check.py --visual ../new-build
~~~

The tested versions are Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11, and pdfTeX 1.40.26. Use matching renderer versions for the page digest check. Typesetting requires the packages listed in paper.tex and the corresponding Palatino, Helvetica and Courier fonts. The calculation ran in the cloud. On systems with RLIMIT_AS, limit.py imposes a per-process address-space limit of 27,500,000,000 bytes or a lower inherited limit. Use an external job limit to enforce aggregate memory limits or limits on other systems.

## Mathematical checks

| Equations | Programs in code | Scope |
| --- | --- | --- |
| (1)–(4) | documents.py, mirror126.py, poles126.py | Input indices, sign convention, four input orbits, residual table and the earlier fourteen bounds |
| (5)–(18) | identities_no127.py, no127.py, no127_replay.py | Rational substitutions and two exhaustive interval proofs |
| (19)–(22) | cubics122.py, rows126.py, direction126.py | Affine polynomials, determinant rows and the twelve necessary tests |
| (23)–(31) | anti127.py, minors127.py, exception127.py | Jet conditions, exact integer interpolation, gcd, seven row membership tests |
| (32)–(40) | equalx127.py, directx127.py, eliminate126.py | Determinants, projective local lengths, modular checks and terminal specializations |
| (41)–(47) | prop127.py, prop_direct.py | Proportionality identities, resultants and three ideal membership tests |
| Controls | controls127.py | Rational endpoint checks and nine deliberate perturbations |

The two interval proofs generate and check every leaf on demand. Both logs include a deterministic SHA-256 digest. The archive does not need a precomputed leaf list. The integer arrays minor0.json and minor1.json are in ascending powers of d, including zero coefficients, with no content removed. The reference data remaining124.json provide the zero-based indices. Each remaining-order entry has a numeric field retained from the earlier table, the signed word and the doubled pair. Use the index in the 38-entry table when identifying a word.

## Supplementary checks

| Program in code | Calculation |
| --- | --- |
| reflected127.py | Recover the five values in the reflected chart and check (16) at the original O-root. |
| modminors127.py | Evaluate both 84 by 84 determinants at every interpolation node in two prime fields, for a total of 3,290 evaluations. |
| local127.py | Recompute all 14 lower bounds of (37) by a different projective change, using full polynomials over the rationals. |
| norm127.py | Use norms and exact number-field gcds to test the four nonlinear factors of (36) and both terminal values in (40). |
| prop_rank127.py | Check the three terminal memberships of (47) by rational row reduction on multiples of total degree at most six in d and c. |

Each program writes to standard output. The five additional logs have the corresponding base names in results. Some programs share equations, determinants or an arithmetic library with the original checks. Their scope and shared inputs are specified in REVIEW.md.

## Dependencies

The three references in ZENODO.md supply the split model, the input reductions and the fiber-algebra conditions. Earlier proof archives are not duplicated. The theorem statements and derivations are in the paper. A successful replay verifies the finite computations and internal consistency subject to these mathematical inputs.
