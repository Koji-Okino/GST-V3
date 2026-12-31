# GST v3.78 — Preprint

## Comparison with review record 92

Theorems 1 and 6, Lemmas 2–5 and the numbered displays (1)–(29) retain their mathematical content. The body changes are confined to pages 3 and 9 of the English paper and Sections 2 and 7 of PROOF_ja.md. The proof still covers the five choices of a fixed center. All ten factors enter the syzygy.

- R1. Section 7 now applies the proof of Lemma 3 explicitly. For a nonzero scalar, ℓ = 4. After normalization, (9) and a unit minor in each row give (14)–(15) in the required degrees. At a root of D, simultaneous vanishing of wᵢ and zᵢ would contradict a unit minor. Equation (8) forces a simple root. The two class values of zᵢ/wᵢ have equal squares and are distinct, so they are opposite and nonzero. The degree difference is four. The finite residues sum to 3M/4, in conflict with the coefficient −2 of 1/x at infinity.
- R2. Section 2 attributes constancy and independence of the pair to v3.76, Lemma 3. Linearity follows from (6) of the present paper. The corresponding step in v3.76 occurs in the proof of Theorem 1 immediately after (12).

Section 7 also notes that the divisor A + αᵢ in the Wronskian normalization is positive for zero weights. The three counts preceding (26) now give the total retained degree, the bound at the center and the bound summed over all labels.

The five mathematical and computational checks, both solver modules and the deposit fields are unchanged. The build and document checks use the release filename and the PREPRINT header. The local checks and the calculations with synthetic inputs do not establish the existence of a global example or any claim of priority.

## Ten checks for the release

1. Check the use of v3.74, v3.76 and v3.77 in (1)–(8), including the normalization of the constants, the rank-one implication, row gcds and the exact order at a multiple projective root. Distinguish the five allowed sets from arbitrary sets of six.
2. Verify regularity of DE_ij and the independence, degree and linearity of the scalar in (9)–(10). Check the coordinates of u, the sign in the polar formula and the degree-zero argument at infinity.
3. For zero scalar and nonzero discriminant, check (11)–(13). In particular allow D/F and F to share roots, account for retained multiplicity, and verify the contradiction on a leaf with zero deletion degree.
4. In (14)–(15) check normalization to scalar one, the contraction and determinant signs, degrees, the proof that all w_i are units at omitted roots and the need for opposite nonzero ratios there.
5. Recompute the determinant expansion (16)–(18), the signed product of constants, the factor 2, the cancellation of the common derivative and agreement of the five interpolants. Verify each identity in (19).
6. For (20)–(22) check every finite point off B, including a pole of one node. At finite nodes compute all three residues in the cubic and the cancellation at a tested root. At an omitted root verify the sign and the residue 1/4.
7. For (23)–(24) check the two-pole and three-pole cases and the absence of higher poles in J. Verify the choice of affine chart, the derivative transformation at infinity, the finite sum 6 and the coefficient −2. Check how the contradiction proves equality of all five kernels.
8. In (25)–(27) allow constant factors, zero weights and repeated roots. Check parity, regularity for negative degree, the lower bound on h before using the nonvanishing of y, the two assignments and the need for three distinct edges.
9. Check the real crossing sign and conjugation argument forcing exactly four partial deletions. Recompute (28)–(29), especially the single factor G, the residues −r/2 and r at omitted roots, the total original multiplicity V_* + 4 and the final contradiction.
10. Compare the English and Japanese proofs, rank and recovery code, all test logs, the two build records, the saved PDF, checksums, deposit fields and directly used references. Keep the local and synthetic checks separate from the existence problem and from an independent assessment of novelty.

The existence of a degree-thirty example, attainability of 52 distinct roots, other sets of six, smaller tests and optimal bounds remain open here.

## Extraction and rebuild record

The pre-release ZIP contained all 24 files other than this note and SHA256SUMS.txt. After extraction into a fresh directory, all 24 file digests matched. Running the six entry points again reproduced each log byte for byte. Two new two-pass builds reproduced both recorded TeX outputs. Text and 100 dpi RGB pixels agreed on all 12 pages with the separately stored PDF retrieved for inclusion here.

The following hashes identify the files used for this comparison. See README.md for commands that reproduce the filtered list and check the two downloads.

    SHA-256 of the 24-line manifest
    5083b2b66df9d65ac1574a47c2843c78fe76f0b2d731539a64b64d606f72ddbe
    Standalone PDF after retrieval, 220273 bytes
    c66562e02339a4db1a260476ed0f58533b10de1785ebc9738c42a954122575df
    TeX output after extraction, builds A and B, 180696 bytes each
    be73a034e207859f93bbf38f45e0588a523f3f470834a7e6105203b4ecfd7c53
    Source paper.tex
    9dae25a2230302661f2feb3067d99d6ef6267b6d87641f2cb948ac551efecf19

The delivery record gives the final ZIP digest separately. The archive cannot include its own final byte digest. A comparison of the two downloads checks the PDF independently of the typesetting environment.
