# Generative Structural Theory v3.177 — Residual Degree at Least Eight for Real Binary Forms of Degree Twelve at Gap Six

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25716377

GST_v3.177_EN.pdf contains 35 pages, three sections, four theorems, a proposition, a lemma and 60 numbered displays. The source is paper.tex. PROOF_ja.md contains the Japanese proofs. ZENODO.md gives the deposit fields and four direct references.

## Scope

Page 2 defines the splits, residual degree and notation. The three sections begin on pages 3, 13 and 24.

1. Pages 3–12. In degree twelve at gap six the real residual degree is between 8 and 12. All seven remaining profiles with residual degree six are excluded. There are 191 candidates in degree twelve and 267 in degree fifteen. Of the 458 remaining profiles, 54 in degree fifteen satisfy A ≥ 5. Outside this test are 191 in degree twelve and 213 in degree fifteen. The 54 profiles at degree twelve and E = 8 belong to this latter group of 404. Existence is open in each degree.
2. Pages 13–23. For nonics with d = 18, fix the profile, labels and source coordinates. Count distinct geometric completions modulo translation and scaling. Theorem 2 improves 481 bounds, with 4,353 of the 5,166 choices now bounded by four. Three choices still have bound eight. Proposition 1 gives necessary identities if that bound is attained.
3. Pages 24–34. In the marked incidence assume characteristic zero, rank four, g < A and b > 0. Theorem 3 bounds the total unmarked critical order and proves equality at n − g = 6. Theorem 4 gives sufficient conditions at generator count one above height. The gap lemma allows noncoprime input. Global equality in general remains open.

Page 35 gives questions and references. The earlier results are used as stated. The scripts check finite arguments and selected identities. The general proofs require mathematical review.

## Inputs and outputs

All five files in data/ are byte copies from GST_v3.176_distribution.zip, SHA-256 01eaf6b6228d0612cada5fffb3bb32435bbc1b824465a07ed10ad533a85f51a9. The four TSV files came from results/ and minimum163.txt came from data/. The 478-row gap176.tsv includes thirteen prior exclusions. Only the 465 retained or outside rows enter this version. The five rows in four176.tsv and the three in eight176.tsv are unchanged.

The split order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Preserve leading zeros. The observed field lists a set of five splits. Each TSV file has one header line.

| File under results/ | Rows | Meaning |
| --- | ---: | --- |
| gap177.tsv | 465 | Of these, 54 retained and 404 outside remain. The status names identify the scripts. The five real rows use order and sign tests, with the zero fiber if needed. The fiber row is excluded by local singleton signs. The sextics row uses cross ratios. The edges field gives multiplicities in pair order. |
| boundary177.tsv | 59 | All remaining rows at (n,E) = (12,8) or (15,4). |
| five177.tsv | 5166 | Old and new upper bounds. A dash means inheritance. |
| witnesses177.tsv | 481 | One certificate per improved choice, in the order of the main table. |
| seven177.tsv | 50 | The choices with bound seven or eight. |

The certificate columns a, b give the centers and inner lists the records in the plane of x. The column s gives the second split, of weight one except in forced. The last two columns u and v are used as follows.

| Method | u | v |
| --- | --- | --- |
| forced | Center whose alignment differs | Records in the second plane |
| zero or mixed | Outside record | Which height difference is zero |
| rank | First outside record | Second outside record |
| partner | Center defining the common height | Two records at that height after removing the partner of x |
| repeat | First record | Second record with the same pair |
| line | Three collinear height pairs by record | Unused |

## Reproduction

Tested with Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6. Use a clean tree without extra files, including bytecode caches. From the root run either command. The second assumes the original archive is one directory above the extraction.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.177_distribution.zip
~~~

The runner checks the exact manifest, then compares the standard output of ten scripts with their logs under results/. The archive option also checks every path and byte of the ZIP against the extraction. Assertions must be enabled. Each entry point loads limit.py by its resolved sibling path. Both commands work with PYTHONSAFEPATH=1, without adding the script directory to PYTHONPATH. The address space ceiling in code/limit.py is 27,500,000,000 bytes per process on platforms with RLIMIT_AS. Use an equivalent external process limit where this facility is absent.

| Script under code/ | Connection with the proof |
| --- | --- |
| real177.py | Enumerates the first five rows of (8), then tests the simple-zero obstruction (9). |
| fiber177.py | Checks the sixth row by the two singleton signs after (10). The 720 walks reduce to 12 and then to zero. Also checks (3), (11) and the nine samples in (12). |
| reverse177.py | Recomputes the six sets of allocations by a different enumeration and reverses the transitions. Compares the actual sets of allocations, multisets and walks with the forward implementation. |
| sextics177.py | Checks the seventh profile by sign counts and verifies the factor and derivative calculations of (13)–(18). |
| profiles177.py | Recomputes all residual edges and verifies the seven deletions and both profile tables. |
| records177.py | Regenerates the choices from the inherited profiles and applies (20) by integer incidence tests. |
| witness177.py | Uses successive indicator differences and exact rational coordinates to check all 481 certificates separately. Verifies all bounds and both sublists of 50 and 784 choices. |
| sat177.py | Checks the three coordinate systems and symbolic identities for Proposition 1, including the sign of (40). |
| low177.py | Tests (47) below (55) in (58), including the exceptional relation (59) and the determinant in (60). Checks 229 gaps and 56 semigroup members on fourteen pairs. |
| documents.py | Checks inputs, references, tables, paired displays and the distributed PDF. Supports strict comparison below. |

The columns of the six rows in reverse177.log are the profile and the five counts of (8). The forward and reverse traversals use the same mathematical transition rules. Agreement checks their implementation, including the orders and signs on both sides of an event. Both implementations verify the reduction from 720 to 12 to zero for the sixth profile. In the forward calculation each of the nine values in (12) is tested on all 720 walks. The local signs exclude all 6,480 trials. Tracking only the sign of r − r₀ leaves 480 trials, all with x = −3. The last two rows of sample counts in fiber177.log report these tests separately, in the order of (12). The final profile also has an analytic proof without enumeration.

Use --write with profiles177.py or records177.py only in a separate working copy to regenerate the TSV tables. The profile calculation uses the logs of the real and fiber checks, verified earlier in replay.py. Assertions are part of every check.

## Rebuilding the PDF

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.177_EN paper.tex
~~~

For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.177_EN.pdf ../B/GST_v3.177_EN.pdf
~~~

Each fresh build passed to documents.py is compared with the distributed PDF by text, URI links and RGB pixels at 100 and 200 dpi on all 35 pages. The strict option also checks the hash of the fresh build before provenance metadata was added to the distributed PDF. A different engine version, including pdfTeX 1.40.25, can change the binary hash even when all page comparisons pass. For a content check across installations, run the following command.

~~~sh
python -B code/documents.py ../A/GST_v3.177_EN.pdf ../B/GST_v3.177_EN.pdf
~~~

A content match alone does not certify a byte match. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | 2a91aeec2b60f7d7bb064d154bf8b4bb99fac423bf7f95fbeb3c6b0bf906e671 |
| Distributed PDF with C2PA metadata | e1dedce77516d1cfedc2b03c35affc1ab797f88bbbd207ed60edbaf4cc2cc9b6 |
