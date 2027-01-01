# GST v3.11 final release notes

Date: 2026-12-12
DOI 10.5281/zenodo.25093159

## Input identity

GST_v3.11_research_draft_01.zip: 14,541,701 bytes
SHA-256: 2cb116cb38f0555a9a091f40331e55e49dc4336c3674da16143e702f3f72d07d

GST_v3.11_research_draft_01_EN.pdf: 195,523 bytes
SHA-256: 51217f2eea4be085d45c18a7ada92759d09d94936a001e9e9d7748b5da5180a2

The supplied bytes match these full hashes. All 114 entries in the draft
manifest match, with complete coverage, and its PDF equals the standalone
input byte for byte.

## Release changes

- Rename the deliverables to GST_v3.11.zip and GST_v3.11_EN.pdf.
- Replace the manuscript's running RESEARCH DRAFT 01 header by PREPRINT,
  and Research draft 01 in its closing status by Version v3.11.
  The manuscript's mathematical text, tables, references, date and DOI are
  otherwise unchanged.
- Update release status and delivery instructions in README.md, CHECKS.txt,
  HANDOFF.md and REVIEW.md. PROOF_ja.md changes only its draft status to final.
- Align reproduction/initial_attempt.md with CHECKS.txt: the initial stderr
  was transcribed from the tool result. The stderr bytes and the disclosed
  source-snapshot limitation are unchanged.
- Use semicolons between the same six keyword terms in ZENODO.md. Its title,
  description, references, date, DOI and creator information are unchanged.
- Add REVIEW25_REPORTED_SUMMARY.md, clearly identifying the user-supplied
  report and the absence of the original record/checks25 files here.
- Add release_checks/ for new reproduction and packaging evidence. Historical
  reproduction/ output remains the draft's output, not this release's rerun.

Original research Python files, label tables, certificates, numerical results,
source manifests and literature note are preserved byte for byte. Selected
superseded editorial documents and the original manifest are retained under
release_history/draft01/. The original Japanese note and draft PDF are not
duplicated in that history; their input identity is recorded above and in the
original manifest. Only the current English PDF and PROOF_ja.md are supplied.

## Review and verification scope

The supplied report of record 25 states zero mathematical discrepancies and
zero required corrections across the seven review items. It also records the
review-program corrections and the optional provenance-wording observation.
Its original 31,500-byte record and 24 checks25 files were not supplied here;
this release does not assert that they were read or independently verified.
Keep them in the existing work folder.

The fresh four-command run in release_checks/ checks reproduction of the
unchanged evidence. This is preparation-side reproducibility work, not
independent scientific verification. All commands retain the
27,500,000,000-byte address-space cap. The finite scope and open questions
remain exactly as in the manuscript.

## Distribution

The delivery service added PDF provenance metadata. The saved PDF was read
back and its page text, all six 1.4x renderings, URI links and outline match
compilation. The archive includes that exact saved PDF; the check is recorded
in release_checks/pdf_delivery_check.json.

SHA256SUMS.txt covers all other final archive members. The standalone and
archived final English PDFs are identical. Delivery sizes and full hashes are
provided in the accompanying message. The final ZIP and English PDF are to be
copied to the existing L: V3/v3.11 root and G: My Drive AI/V3/v3.11 root, then
read back and compared. Neither destination was accessed in this session.
Publication to Zenodo is by Koji Okino.
