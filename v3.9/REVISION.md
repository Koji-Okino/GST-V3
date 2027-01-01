# GST v3.9 release changes

Date: 2026-12-12
DOI 10.5281/zenodo.25073559

## Input identity

The supplied draft ZIP has SHA-256
cae29f9e392918f7ceacc11db8bf1db9311e0249d6024290ccaf1dd6e8c1ef44.
The supplied English PDF has SHA-256
010c9b66107874a5ded4c47f55d5b783d515f7a9c61293db62206226d5f1148c.
These agree with the leading and trailing hash fragments in the supplied
review summary. All 42 draft manifest entries pass, and its archived PDF is
byte-identical to the supplied standalone PDF. The DOI was already correct.

## Changes

W1: PROOF_ja.md now derives impossibility at every record length from
Theorem 1 and the six-bit optimum of the entire 45-state layer X. It no longer
uses the selected seven-bit reading policy as an impossibility argument.

O1: The English and Japanese proofs and registration description now note
that the displayed table permits a six-bit read in T_{8,1}. Its minimum read
lengths on T_{7,0}, T_{8,1}, T_{8,0} are 7, 6, 7. At six bits, respectively
35 of 36, 36 of 36, and 43 of 45 prefixes are distinct. The API retains its
uniform seven-bit policy on the three larger cells. No theorem, codebook,
certificate, or encoder behavior has changed.

Draft status labels have been replaced with release labels. Documentation
and checks now distinguish the retained draft runs from the fresh release
checks. The English PDF has been rebuilt. No Japanese PDF is supplied.

## Verification and limits

All original Python files, all seven evidence/table files, and both source
manifests match the attached draft byte for byte; see
reproduction/draft01_comparison.json. All eleven inherited module hashes pass.

The fresh release commands are build_evidence.py, verify.py and make_tables.py.
All pass, and all seven evidence files remain unchanged. Large-cell prefix
lengths above are checked directly. See reproduction/release_check_summary.json
and run_release_checks.py for results and the exact checks. Every command
uses the 27,500,000,000-byte address-space limit.

The full graph check check.py was not rerun for these wording changes. Its
successful initial run, along with the original four-command measurements,
is retained in reproduction/ and identified as historical in CHECKS.txt.

The user supplied a summary of review record 23, not the original report or
its programs. Their execution was not independently repeated here. The
reported review and all delivered checks are preparation-side work, not
independent scientific verification. The universal endpoint remains open
in 57..61, and no larger-ring seven-bit sufficiency is asserted.
