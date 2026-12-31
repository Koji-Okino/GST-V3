# GST v3.110 | Preprint

Thirteen Moving Roots for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25453870

The English paper is GST_v3.110_EN.pdf. Its source is paper.tex. The Japanese proof PROOF_ja.md has the same 46 numbered displays. ZENODO.md supplies the registration text. REVIEW.md describes record 125, subsequent revisions and the limits of the verification. The date and DOI are supplied metadata.

## What the paper proves

Under assumption (1) and transcendence degree one, every nonzero derivation moves at least thirteen distinct split roots. The 59 twelve-root vectors remaining from v3.109 consist of 56 excluded by height certificates, the fixed word 112202022 and the reflected pair 011222112 and 101212221. Sections 6 and 7 exclude the last three. The separate proof in Section 5 concerns a word already covered by Section 4.

For thirteen moving roots, the eight selected certificates and reflection exclude 16 of the 67 initial words. The 51 words in results/remaining51.tsv describe necessary conditions only. Existence of a realization, finiteness and the general bound in degree nine remain open.

Sections 9 and 10 drop the transcendence hypothesis. A special first cubic lowers the degree bound to 29,376. The bound of 132,192 on the size of the normalized labelled real set assumes finiteness.

## Reproduction

Extract the archive into an empty directory. Run the following commands there with assertions enabled. Use Python 3.12 and disable bytecode files so the manifest check sees exactly the distributed files. The reference environment used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. No LP or SMT solver is needed.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py

If both archives are available one directory above the extraction, the following variants also compare against the original ZIP members.

    python -B code/manifest.py ../GST_v3.110_distribution.zip
    python -B code/replay.py ../GST_v3.109_distribution.zip

SHA256SUMS.txt covers every other member. The optional archive check also compares the manifest itself. data/source_sha256.txt gives the hash of the v3.109 archive, followed by 13 unmodified members. These comprise the 11 inputs of draft 01 and two additional tables for the recount in Section 8. The earlier results/final.tsv is needed by an imported height module. Some inherited scripts have stand-alone drivers for earlier distributions. Use the replay above for this paper.

The replay checks the inherited hashes, runs 11 programs in a temporary directory and compares 11 logs and six regenerated TSV files byte for byte after normalizing line endings in standard output. The column computations take most of the time. Progress is reported as each program finishes.

The default execution is serial. On systems with RLIMIT_AS the address space limit is 27,500,000,000 bytes or a lower existing limit. The optional --parallel switch uses up to four workers limited to 6,000,000,000 bytes each. On systems without RLIMIT_AS, use serial execution and enforce the memory budget externally.

## Where to check a claim

| Paper | Inputs and checks |
| --- | --- |
| Sections 1–4 | results/remaining59.tsv is the input to code/routes.py. The 30 certificates in data/routes.json give the extra marks, plane lists, pair modes and integer weights. Results are in results/stages.tsv and results/balance.tsv. |
| Section 3 | code/pair_alt.py checks the edge deletions a second way. The two methods share the column construction and ordinary pruning. The 35 pair stages record 45,909 edge deletions. The 905 loops are included in that sum. |
| Section 4 | In each weight row a letter denotes the contact at infinity. A mark and letter separated by a dot denote the difference from that contact. A plane name denotes its difference in (17). |
| Section 5 | code/stationary.py and code/stationary_check.py check data/stationary.json using the same list of rules. The record counts are 3,240 integer combinations and 2,978 branching steps. |
| Sections 6–7 | code/identities.py checks coefficient identities and degrees. code/last.py checks each round of the conditional filter. The 27 final columns are in results/last27.tsv. Columns beginning with E1- denote differences of minima. The other columns list contacts by mark and then split. |
| Section 8 | code/crosscheck.py reads data/survivors.txt and results/f_assignments.tsv. code/thirteen.py uses data/routes13.json. The corresponding files are results/initial13.tsv, results/stages13.tsv and results/remaining51.tsv. |
| Sections 9–10 | code/special.py and code/second.py build the matrix from the same normalized model and use different elimination procedures. The first program also verifies the two partial derivatives in the text after (42). |

## Rebuilding the PDF

Use a new directory outside the extraction. Each of two clean builds runs pdfLaTeX twice with shell escape disabled. The recorded tools were pdfTeX 1.40.26 from TeX Live 2025/dev on Debian, with standard English hyphenation and the font maps for the packages listed in paper.tex. The script sets SOURCE_DATE_EPOCH to 1797897600.

    python -B code/rebuild.py ../build110
    python -B code/pdf_check.py ../build110

The PDF read back from storage is the one in this archive. Its internal serialization differs from the two identical TeX outputs. results/pdf_check.json records both types of digest, extracted text hashes and RGB pixel hashes at 100 dpi for all 21 pages. Exact reproduction of bytes and page hashes depends on the TeX installation, fonts and renderer versions.
