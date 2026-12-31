# Finalization record — GST v3.35

14 December 2026 · DOI 10.5281/zenodo.25149756

## Inputs and comparison provenance

The attached draft ZIP contains 51 files. All 50 SHA256SUMS.txt entries match, and its English PDF is byte-identical to the attached standalone PDF.

- Input ZIP: GST_v3.35_research_draft_01(1).zip, 405,174 bytes; SHA-256 `d8acaab56f905b9de1dc2f22ed79831d4246d024b5d32bf13ba7f906f27d2813`.
- Input PDF: GST_v3.35_research_draft_01_EN(1).pdf, 218,777 bytes; SHA-256 `3530fc3f53d772970dfcdd547ab0b6ab7f1bd1cbf647d4aa2fab48fd12ec0bd3`.

The user supplied a prose summary of Claude comparison record 49. The underlying literature_check_49.md and checks49 files were not attached and were not inspected in this session. The reported record is 44,989 bytes with SHA-256 `77de9af538450302af6ba71a2341f11eba4c6e6276fae1bb8e84059b417554fd`; these are reported identifiers, not measurements made here. No claim of external scientific replication is made.

The supplied summary reports no new mathematical findings. It reports checks of all twelve rule graphs and 2,329,001 path pairs; all twenty retained-pair geometries; palette and cut-assignment enumerations; endpoint domination; all 69 scenarios and 135,378 counts; all 64 ordered record-3 path pairs; 5,772 optimal witnesses; 461,760 constructed optimal histories; 213,660 matching histories through the preceding comparison program; fifteen examples; and inherited/document identities. These are the reported comparison's scope, not additional execution counts for this release. Its 13,126 coloring/palette configurations and the distributed C++ program's 25,424 interval-specific eight-point assignments describe different enumerations.

The summary explicitly says the distributed programs, C++ program, generator regeneration and saved-package recomputation were not run for that comparison. It also limits PDF image inspection to two places on page 7. The checks executed for this final release are recorded separately in VALIDATION.md and results/readback.json.

## Disposition of R1

R1 observes that the inline options `--endpoints`, `--retained-pair`, `--out` and `--rebuild` appear as single dashes in the draft PDF. The source's `\codes` command uses Courier text; its font ligatures combine consecutive hyphens.

The final source adds `\DisableLigatures{encoding = T1, family = pcr}`. All four inline options must now extract as two literal ASCII hyphens and render distinctly. The verbatim command examples keep their existing characters. The final PDF is rendered and reviewed on every page, with a close view of the corrected options.

## Release changes

- Replace the draft header with FINAL VERSION; replace the draft-only review paragraph with the final comparison status.
- Shorten the option-help paragraph without changing its meaning, keeping the layout within seven pages.
- Rename the English PDF to GST_v3.35_EN.pdf.
- Update README.md, REVIEW.md, FORMAT.md and PROOF_ja.md to the final status, with this change record and supplement-01 instructions.
- Update only the release label in code/verify.py and results/verification.json; update code/document_check.py to require the final header and typography correction.
- Preserve the mathematical statements, formulas, proof arguments, numeric algorithms, all tables/certificates/examples and all 21 inherited files.
- Replace draft PDF/readback receipts with measurements of this final candidate, and regenerate SHA256SUMS.txt.

The Zenodo title, five description paragraphs, six keywords and sole direct reference remain unchanged. PROOF_ja.md is the only Japanese-language document; no Japanese PDF is included.

## Final follow-up

The final-version supplement 01 has not been performed here. It should compare this release with draft 01, confirm R1's four literal option names, verify every final manifest entry, and check the identical standalone and archived English PDF. The draft comparison does not establish an executed review of these final bytes.

Copy the final ZIP and English PDF to `L: ...\V3\v3.35\` and `G:\マイドライブ\AI\V3\v3.35\`, then compare sizes, SHA-256 values, every archive manifest entry and standalone/archive PDF identity. L: and G: are user-side destinations and were not accessed in this session. Files above 400 MB must remain on the PC side. The author performs the Zenodo upload.
