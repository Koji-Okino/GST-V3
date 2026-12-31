# Generative Structural Theory v3.137 · Preprint

Nineteen Distinct Split Roots and Bounds on Endpoint Values for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 25 December 2026 · DOI 10.5281/zenodo.25568004

The English preprint is GST_v3.137_EN.pdf. Its source is paper.tex. PROOF_ja.md contains the Japanese proof. Both texts have five sections, two theorems, one corollary and 42 numbered displays. ZENODO.md gives the bibliographic record. REVIEW.md explains the key steps and the scope of the verification programs.

## Scope

Theorem 1 uses the twelve input orders in v3.136. All six representatives in (3) are excluded. For the real problem the split product has nineteen distinct projective roots. At most two of I, L, N and O can supply real pairs.

Theorem 2 counts possible values of the opposite endpoint parameter at length three. The bounds are 372 in general and 369 at a fixed value of 1/2. Corollary 1 concerns distinct directions above an endpoint pair. A repeated root of an eliminant and a multiple scale in a fiber are different notions. The degree estimates are upper bounds. No assertion of existence is made.

## Run the checks

Use a clean extraction. The archive has no wrapper directory. Keep any virtual environment and all newly generated logs outside this directory. The reference environment uses Python 3.12, python-flint 0.9.0 and PyMuPDF 1.26.6. No optimizer is needed to verify any certificate. Run without Python optimization. On systems with RLIMIT_AS the programs use code/limit.py to cap the address space per process at 27,500,000,000 bytes or a lower existing limit. The replay is sequential.

```sh
python -m pip install -r requirements.txt
python -B code/manifest.py ../GST_v3.137_distribution.zip
python -B code/replay.py --full
python -B code/replay.py --audit
```

The manifest command also works without the ZIP argument. It verifies all other files and rejects extra files. With a ZIP path it compares every member, including the manifest, with the extraction. The replay compares stdout with results/NAME.log and normalizes CRLF. The default is --standard. Use --supplement for the five auxiliary checks. The --full option runs all ten checks in the two tables below. The --audit option runs three further calculations, comparing each output with its log in audit/.

| Standard check | Operation |
| --- | --- |
| cubic137 | Verify the original order list and reflection pairs, regenerate the tests and check the five integer sums. |
| quartic137 | Divide by the complete finite invisible product and verify the last identity in 29 variables. |
| endpoint137 | Derive the polynomials, check column divisibility, Laurent degree bounds, two integer slices, gcd and exceptional minor. |
| documents | Compare the 42 displays, metadata, references and document counts. |
| pdf_check | Check the source and build digests, PDF metadata, links, numbering, text and page pixels. |

| Supplementary check | Operation |
| --- | --- |
| dense137 | Use projective sign tests and series inversion to reproduce the cubic tests, square terms and all quartic base tests. |
| changes137 | Change each selected weight by one separately, testing for a nonzero residual and restoring the original sum. |
| direct137 | Compute the 26 expressions on six integer tuples by monic division in the form variable at six scale values. |
| degrees137 | Recompute the Laurent maxima by polynomial composition after clearing a common power. |
| slices137 | Test 417 evaluations per slice at the prime 1000033, then check the gcd and the exceptional minor. |

The supplementary checks share some input generation with the standard programs. In particular the second degree and slice checks start with the 26 symbolic polynomials. The direct evaluation test checks them at specific points. The integer calculations in the standard checks carry the proof.

### Three additional calculations

| Program in audit/ | What it checks |
| --- | --- |
| weights137 | Rebuild the products and squares over the integers with FLINT. Sum all six certificates and check the two row 61 evaluations by their explicit formulas. |
| shift137 | Transform each entire row and carry out the triangular subtractions in both variables. Recover the bounds 416, 372, 413 and 369. |
| grid137 | Check both determinant slices at 417 nonintegral rational points each. Verify the primitive gcd by exact division and a modular Bézout identity. Compute the exceptional minor after clearing denominators. |

The first calculation reuses the basic test generators. The other two start with the 26 symbolic polynomials from endpoint137. The rational grid and the integer interpolation use different nodes and share the FLINT integer determinant routine. See REVIEW.md for the degree argument and the checks on the cofactors.

## Integer certificate formats

All array positions are zero-based. In sparse monomials, labels 1 through 4 are the nonzero finite marks. Labels 5 through 10 are the hidden sums in F,H,I,J,L,N,O order with the double omitted. Label 11 is the common sum S at a double pole. For a simple pole, 11 through 14 are the four W parameters instead. The six products are 30 through 35. The four U, four V and four Y parameters start at 40, 50 and 60. A monomial is a sorted tuple of labels, with the empty tuple representing 1.

- data/orders136.json is the unchanged predecessor input. Each entry gives the representative number, word and double letter.
- data/cubic137.json contains records [representative, word, double, pole position, pairs, weights]. Each pair gives the two integer vectors of f and L in (14). In the weight list [index, coefficient], the indices first cover the strict list, then the equations, then the pairs. For the lists see cubic135.build for a double pole and simple137.build for a simple pole. Primitive normalization divides by a positive gcd. Repeated polynomials retain their first position.
- data/quartic137.json contains the word and two lists. A positive record [factors, weight] uses factors [j, i] for the i-th member of A_j. An equation record [j, i, monomial, weight] multiplies the i-th member of B_j by the indicated monomial. Weights 1 through 3 use cubic135.start. Weight 4 uses long137.build in contrast order and finite mark order, retaining the raw signs and skipping identically zero equations. The inverse-series check uses the substitution z = -1/X. Division by 1 + s z + p z^2 subtracts both terms formed with earlier quotient coefficients.

The five cubic certificates have 3,210 nonzero weights in total. The quartic certificate has 1,743. All 4,980 coefficients across the six identities vanish over the integers. Search involved floating-point linear programming and exact recovery of integer relations. Verification uses the original variables and no search step.

## Endpoint elimination

The scalar polynomials are the six of (31) followed by the ten minor quotients and their reflections, interleaved as specified after (32). The coefficient routine for the second scale coefficient differentiates twice, with the extra factor of two removed as positive content. The 55 monomials are ordered by total degree and then by increasing X exponent.

The matrix changes in (35) are for degree estimation only. Column divisions in (38) use the untransformed matrix. The retained 52 rows for (41) omit positions 46, 47 and 50. The deleted columns have Y exponent at least eight. The minor is evaluated before removal of the factors in u.

data/slices137.json holds D0(2,s) and D0(3,s) as integer coefficient arrays in increasing exponent order. Newton interpolation uses 0, -1, 1, ..., -208, 208 and checks -209. The primitive gcd is calculated over the integers. The separate modular test uses the disjoint set 300 through 716.

## External inputs and typesetting

The prior archives are optional for replay. For the provenance check put the six distribution ZIPs for v3.129, v3.130, v3.133, v3.134, v3.135 and v3.136 together outside this extraction. The argument is their directory.

```sh
python -B code/priors137.py ../priors
python -B code/rebuild.py ../fresh_build_137
python -B code/pdf_check.py ../fresh_build_137
```

Compare the first output with results/priors137.log. This checks the original archives, citations, inherited displays and input list. Earlier theorems are used as cited. This program does not reprove them.

The build directory must be new. Two separate two-pass pdfLaTeX jobs are run with shell escape disabled. The archived logs record pdfTeX 1.40.26 and the digest of each TeX output. The distributed PDF includes additional storage metadata. Its separate digest, the common source digest and the rendered page digests are in results/pdf_check.json. The strict build comparison uses the archived TeX digest for newly typeset files. It also compares all extracted text and RGB pixels at 100 and 200 dpi with the included PDF. For a visual comparison that allows a different TeX binary output use the following command with the same renderer versions.

```sh
python -B code/pdf_check.py --visual ../fresh_build_137
```

The visual command still requires matching text and pixels and reports the two TeX digests. Keep the English PDF, paper.tex, PROOF_ja.md and ZENODO.md together with the verification files.
