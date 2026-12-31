# Generative Structural Theory v3.119

**Final distribution** · 23 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25507250

## Reading guide

GST_v3.119_EN.pdf is the 18-page English preprint. Its source is paper.tex. PROOF_ja.md gives the Japanese proof. The two texts have seven sections and the same 48 numbered displays. ZENODO.md gives the registration fields. REVIEW.md records the scope of the checks and explains the changes following review record 134.

The five coordinates describe the open scheme of (3) with local lengths preserved. The length bounds for the scheme and its reflection quotient are 46,854 and 23,427. At a real solution at least fifteen distinct points occur among the nineteen split roots on the complex projective line. Existence remains open.

## Reproduction

Extract the complete archive to a fresh directory and run the commands below from there. Use Python 3.10 or later with assertions enabled and with -B to avoid writing cache files. The recorded environment uses Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. The rendering hashes depend on the renderer.

    python3 -B code/manifest.py ../GST_v3.119_distribution.zip
    python3 -B code/replay.py
    python3 -B code/controls119.py
    python3 -B code/rebuild.py ../build119_new
    python3 -B code/pdf_check.py ../build119_new

The manifest also works without a ZIP argument. To check inherited members directly against the previous archives, supply the directory containing GST_v3.118_distribution.zip and GST_v3.103_distribution.zip as the optional argument to replay.py. Without it the seven checks use data/sources.sha256. The replay runs eleven jobs sequentially and compares their complete standard outputs with results/*.log. The inherited support modules are imported by the new jobs. Running every historical computation is outside the replay. The 24 negative tests change temporary copies only. All eleven jobs run again on the restored copy.

Use a new directory for each pair of PDF builds. The TeX environment here is pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), with the packages declared in paper.tex. Both two-pass builds run with shell escape disabled. The archived TeX digest and the distributed PDF digest are separate. A successful strict run checks the former and compares all pages of the latter by extracted text and 100 dpi RGB pixels. For a different TeX installation the following command still reports both build digests and permits visual agreement alone.

    python3 -B code/pdf_check.py --visual ../build119_new

Use the aggregate computation limit of 27,500,000,000 bytes. Run jobs sequentially. The per-process address-space limit where supported is an extra precaution and does not itself enforce an aggregate ceiling.

## Exact models

The JSON files model_cover, model_d and model_g under data are rational arithmetic circuits. Each node is indexed from zero. A var node takes an input by name, an int node gives an integer and a binary node lists an operation followed by its two earlier indices. Every denominator must be invertible. The zero and unit dictionaries select required equations and open conditions. Auxiliary outputs in read reconstruct the split coefficients in ascending powers of t, excluding the monic leading terms, and lambda. For instance I1 in read is the slope of I. Endpoint subscripts in the paper denote values instead. The two chart files append _0 and _1 for the coefficients of 1 and S in (41).

On the cover the input order is c,z,k,d,g. On either quotient chart use c,z,k,h,r. For the d chart take d=S and g=rS. For the g chart take g=S and d=rS. The charts overlap where r is a unit. When combining counts subtract the overlap once. The model has 10 zero tests and 61 unit tests before descent and 20 zero tests and 62 unit tests on each chart. Redundant unit tests are retained. To convert a circuit to polynomial equations, keep all denominators and unit numerators in the localization. Clearing denominators alone can introduce spurious components.

### From the paper to the circuit

The five quadratic divisors in (19) give the ten zero outputs F0, F1, I0, I1, L0, L1, N0, N1, O0, O1 in the zero dictionary. Indices 0 and 1 denote the constant and linear coefficients of the remainder. These are separate from the read dictionary.

Of the 61 unit outputs, 55 are pair tests. A two-letter key XY gives the norm of X modulo Y. The other six outputs are as follows.

| Key | Quantity | Use |
| --- | --- | --- |
| a | a | F at zero in Section 2 |
| one_b | 1 − b | F at one in Section 2 |
| delta | D | first linear system (15), determinant (21) |
| N0 | N at zero | constant term in (17) |
| delta2 | D₂ | norm of tKN modulo O in (17) |
| h2 | h₂ | normalization in (18), with h₂λ = 1 |

In this convention a = −AG, one_b = BK, N0 = GN and delta2 = GO · KO · NO as circuit entries. The explicit checks keep the divisions visible. The quotient charts require h and the norms of all 61 outputs to be units. Use both coefficients of each zero output, even if the reconstruction away from the solution scheme does not commute with reflection.

The file scale.tsv gives integer coefficients of the primitive necessary polynomial Phi from (23), one exponent tuple per line in order c,d,z,k,g. The reflected polynomial changes the sign of terms with odd combined d,g degree. This polynomial differs from the one-root-per-orbit eliminant, which has not been computed. The --write options of model119.py and scale119.py regenerate their files and are intended for a separate working copy. The usual replay performs comparisons without changing the files.

## Certificates

The five primitive residual polynomials appear in results/res119.log in descending coefficient order. The file data/cert.json groups records [word, D, Q, weights] by representative. D lists the retained double letters and Q specifies the letter sent to infinity. The signed word may have fewer than five marked doubles. A certificate then applies to a longer word after the other inserted doubles have been forgotten.

1. Locate Q ignoring case. Cut immediately after Q. Omit Q itself, keep the suffix, and append the prefix with each letter's case reversed. Read the finite word from left to right, from minus infinity to plus infinity. Use the original signed Q on the left and its opposite on the right.
2. List the primitive five-tuples of Section 7 in increasing lexicographic order. Keep those visible at Q with exactly r_v forced intervals. **Within each row, list the forced intervals from left to right on the line obtained in step 1.** Use this order even when it differs from the order starting at A.
3. The weights begin with the consecutive mark inequalities x_i − x_{i+1} < 0 in increasing i. Next come all interval inequalities in the order of step 2. For a root u in (l,r), append l − u < 0 and then u − r < 0. Omit the bound at either infinite endpoint.
4. The last entries multiply the common-sum equations in the same primitive-row order, including rows with r_v = 0. The checker verifies (48) over the integers. It requires no optimization solver.

For example, cutting AGkIIbHMf at H gives MfagKiiB. The third row of the example on page 16 forces the interval (x₆,x₇). The fourth row forces (−∞,x₁) followed by (x₁,x₃). The first of these contributes only an upper bound. The example is recomputed by code/example119.py.

The boundary calculation uses the closure description and intersection argument of the cited papers. The real-order calculation starts from 48 signed orders, with their completeness taken as an input. The trace example is a separate algebra. No rational test input or solution of the example is claimed to solve the normalized equations.
