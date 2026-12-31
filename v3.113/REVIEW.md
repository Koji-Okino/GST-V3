# GST v3.113 | Proof review and release notes

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25476422

## Scope of record 128

Record 128 examined research draft 01. It reported no finding requiring correction. The review was part of manuscript preparation. It included separate derivations and exact recalculations, rational sample checks and textual checks. Some steps were read only. The reviewers used the order of the rows in order113.py to align the second set of certificates. They did not rerun the distributed programs or typeset the paper.

The release retains all 77 numbered displays, the two theorems, the corollary, both sets of certificates, both TSV tables and the registration metadata. The additional explanations and checks below were prepared after record 128. They have not received a further review under that record. No external peer review is claimed.

## Two proofs of the lower bound

- In (9), nonnegative summands cannot introduce a contact outside the observed support. Up to any proposed first deletion of an actual loop or pair, every actual summand is a common neighbor of the required indices. The necessary tests in [2, Sections 4–5] therefore still apply to their positive sum.
- The first two residuals in (22), formed as left side minus right side, have first-order terms whose sum is (23). This also checks the sign of the derivative relation without using the last identity of (20). The identity checks and five rational Gröbner remainders give the same results as in the draft.
- The second argument uses the monic cubic in [3, (6)]. At M the block value is one, so the congruence fixes the leading coefficient of the degree-twelve form. All 577 lists are tested before restricting the signs at 0 and 1. The reflection restores the leading vector of the degree-nine column. The two auxiliary roots with no prescribed mutual order never occur together in a distance tuple.
- The order test uses simplicity but does not require fourteen moving roots. The count of 46 signed rows applies only under the transcendence hypothesis. The first proof uses no real ordering.

## The boundary computation

At z = 1 in (46), P is the value at one of the earlier affine P(t) and Q is the value at zero of Q(t). This explains the shift by two in (50). The starting cycle in (49) is the closure after both special cubics, using the corrected (50) of [1].

On the plane (60), λ, ℓ, d and Q all vanish. The elimination minor in r,p,z is 16(2−f)⁴Y. Thus the factor λℓ²Q in C has order at least four. After elimination the transverse differential of w−v is zero. The two initial forms in (64) have no common factor.

At the point of (73), take a triple of the form (e+xu, v+yu, w+su). Its span ranges over a dense chart of three-dimensional subspaces. Omitting X₂ and using the order of variables from the paper except for a gives the minor

    −130(797654x + 1931207y − 2266086s + 223366).

The quadratic coefficients r₂ and p₂ are ratios of determinants. At x = y = s = 0 they are 642551/1116830 and −157102/1116830. The series solution of the eight retained equations through order four makes the coefficients of X₂ in orders zero through three vanish. Its fourth coefficient is 308271622133/113391749900, agreeing with (73). Code in supplement.py carries out both the determinant and power series checks. It uses the same defining polynomials as boundary113.py.

The tangent direction a = b with all other displacements zero works along E for every triple. Thus r and p start at order at least two whenever the minor is invertible, and X₁ forces z to start at order at least four. The sample proves nonvanishing of the minor and of the quartic numerator as functions of the point and the triple. For a nonempty open set of triples these functions are nonzero at the generic point of E. This is the step from the sample to length four.

At the centers, the systems of parameters in the ambient regular local rings have lengths nine and ten as sequences. They are regular in the cutting order. The four-plane contributes four after three quadrics. None of the fourteen threefolds lies in this four-plane. Their total weighted degree 52 is removed after the fourth quadric. The two remaining cubic cuts give

    (2(8 × 117 − 4) − 52) × 9 = 16,308.

The proper cuts on a fixed pencil member use the dimension bounds of [1, Section 9]. For the three estimates inherited from [2, Section 11], comparison with the coefficients 1, 3, 6 on the left of (77) gives factors 7/6, 1, 3/2. In particular the last factor applies only when the real set is finite. The new computations use the cited earlier results as premises.

## Reproduction and limits

- The input archive and PDF match the draft digests below. Six inherited files were compared with the final v3.112 ZIP. All four cited titles and DOI strings agree with the supplied earlier releases. This is a metadata comparison and makes no assertion about live DOI resolution.
- The draft replay reproduced seven logs and two tables. The release adds supplement.py and its log. The controls detected all 274 changes in each certificate family and all six deletions of the strict group. These trials measure sensitivity to the specified changes.
- Record 128 describes two earlier checker issues. Its first comparison of (49) mishandled spaces. Its initial test harness also missed two exceptions by counting only explicit negative results. The revised harness reported 20 detections, including the two exceptions, and eight accepted controls. Those experiments are separate from the distributed controls.
- During development of the draft, an exploratory reduction referred to a variable that had already been eliminated. The target was then expressed in the residual polynomial ring. A preliminary restriction on endpoint signs and a tentative ordering of the two unordered roots were removed. An incomplete graph run stopped before enumeration was implemented. Only complete runs underlie the reported counts.
- The local session initially lacked a generated pdfLaTeX format. After generating the format and font maps, both draft builds matched the recorded native digest. Duplicate font-map entries were removed before the clean release builds. A preliminary comparison of reference titles omitted the punctuation following the title. The corrected comparison matched all four entries without changing the references.
- Both clean release builds agree byte for byte. The distributed PDF has a different internal representation. Text and RGB pixels at 100 dpi agree on all 32 pages. The PDF in this ZIP is the retrieved distribution copy. The build logs and per-page digests are in results.

## SHA-256

| Item | Digest |
| --- | --- |
| GST v3.112 distribution | `99f96e12a5c6b9cd87e2fbf1b210a1da807e156be8eea03cc1486935d8fe21ec` |
| Research draft 01 ZIP | `0f0022564e23c8a5503bbb4ad004d48d0838f8e3aee39c0503cc9dd8bc001324` |
| Research draft 01 PDF | `91f209a55f09fb655c06954e2e6f00fb7a1f315770784f49bdb7b58678fee0e1` |
| Record 128, external to this archive | `fd73667bd6be330bbfb339c9dd57abb7fa042f27f47039ff47be198048c9f596` |
| Final paper.tex | `904989b377a242135c9b3f9fafff8a292f7639d8abffc92f95f7db627c15fdab` |
| Final native PDF | `cec6efd38742d8a17e9cfa242df6b415174583b0890b9db971a569c3fa502e3d` |
| Final distributed PDF | `c1330253dcf73ed26edc00def2a41de23d50f09f797ebada54b37c0e388c505b` |
