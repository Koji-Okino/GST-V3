"""Check the distributed PDF, build log digests and optional fresh builds."""

import hashlib
import json
import re
from pathlib import Path
import sys

from rebuild import ROOT, PDF, digest  # sets the same address-space limit
import fitz

RESULTS = ROOT / "results"
RECORD = RESULTS / "pdf_check.json"


def require(test, message):
    if not test:
        raise SystemExit(message)


COMMAND = "python -B code/replay.py --full"


def exact_command(text):
    # Test the complete extracted line. A substring would accept "--full.".
    lines = [line.strip(" \t") for line in text.splitlines() if "replay.py" in line]
    return lines == [COMMAND] and text.count(COMMAND) == 1


def test_command():
    require(
        exact_command("Heading\n  " + COMMAND + "\nText"), "Positive control failed"
    )
    bad = [
        COMMAND + ".",
        COMMAND + ",",
        COMMAND + "。",
        COMMAND + "|",
        COMMAND + " --help",
        "$ " + COMMAND,
        COMMAND + "\n" + COMMAND,
        COMMAND.replace("--", "-"),
        COMMAND.replace("--", "\u2013"),
        COMMAND.replace("--", "\u2212\u2212"),
        COMMAND.replace("-B", "\u2011B"),
        COMMAND.replace(" --", "\n--"),
    ]
    require(
        len(set(bad)) == 12 and not any(map(exact_command, bad)),
        "Malformed replay line accepted",
    )


def pages(path):
    with fitz.open(path) as pdf:
        require(len(pdf) == 13, "Expected 13 pages in " + str(path))
        texts = [p.get_text() for p in pdf]
        require(
            all(
                "PREPRINT" in s
                and "v3.154" in s
                and "27 December 2026" in s
                and s.strip().endswith("/\n" + str(i))
                for i, s in enumerate(texts, 1)
            ),
            "Header or page number mismatch",
        )
        require(
            all(ord(c) >= 32 or c == "\n" for s in texts for c in s)
            and all("\ufffd" not in s for s in texts),
            "Text extraction issue",
        )
        require(
            not any(re.search(r"\b[A-Za-z]-\n[a-z]+", s) for s in texts),
            "One-letter word break detected",
        )
        require(
            not any(re.search(r"\bre-\nal\b", t, re.I) for t in texts),
            "Unexpected word break in real",
        )
        require(
            not any(re.search(r"[A-Za-z]-\n[A-Za-z]", s) for s in texts),
            "Unintended hyphenated line break",
        )
        tight = ["".join(z.split()) for z in texts]
        require(all(word in tight[1] for word in (
            "100000322310321","110002311210330","111001103113023","111101102103033"
        )), "Missing profile")
        require(all(word in tight[2] for word in (
            "243a3−918a2−3948a+856=0","b=(81a2−560a−348)/808",
            "y=(−9a2+152a−96)/404","z=(−297a2+1380a−340)/4848",
            "w=(18a2−a−212)/202","(JY,0,WK−JZ,JX,WK)"
        )), "Cubic parameters or tuple")
        require("−100−75−67−64−60−500100130140200210225230240300400500" in tight[3], "Sign nodes")
        require("6276∅18" in tight[10] and "10645344s3−49894920s2+78219465s−42058042" in tight[10], "Real embeddings or trace")
        require("5449843774" in tight[11] and "5449043766" in tight[11] and "Corollary." in tight[11],"Final totals or corollary")
        test_command()
        require(
            exact_command(texts[-1]),
            "Expected the exact command alone on page 13, with ASCII hyphens and no punctuation",
        )
        tags = [int(n) for s in texts for n in re.findall(r"^\((\d+)\)\s*$", s, re.M)]
        require(tags == list(range(1, 40)), "The 39 equation numbers are out of order")
        require(
            [entry[2] for entry in pdf.get_toc()] == [2, 3, 5, 8, 11, 13],
            "Section pages differ from the guide",
        )
        for a, b, p, q in [(1, 3, 2, 2), (4, 11, 3, 4), (12, 20, 5, 7), (21, 33, 8, 10), (34, 39, 11, 12)]:
            found = [
                int(n)
                for s in texts[p - 1 : q]
                for n in re.findall(r"^\((\d+)\)\s*$", s, re.M)
            ]
            require(
                found == list(range(a, b + 1)), "Display pages differ from the guide"
            )
        meta = (ROOT / "ZENODO.md").read_text(encoding="utf-8")
        require(
            pdf.metadata["title"] == meta.split("## Title\n\n")[1].splitlines()[0]
            and pdf.metadata["keywords"]
            == meta.split("## Keywords\n\n")[1].splitlines()[0]
            and pdf.metadata["author"] == "Koji Okino"
            and pdf.metadata["subject"] == "DOI 10.5281/zenodo.25626556",
            "Incorrect PDF metadata",
        )
        links = {a.get("uri") for p in pdf for a in p.get_links()}
        expected = {
            "https://doi.org/" + s for s in re.findall(r"10\.5281/zenodo\.\d+", meta)
        }
        expected.add("https://orcid.org/0009-0003-9273-9813")
        require(links == expected, "DOI or ORCID link mismatch")

        def rgb(page, dpi):
            pixmap = page.get_pixmap(dpi=dpi, colorspace=fitz.csRGB, alpha=False)
            return hashlib.sha256(pixmap.samples).hexdigest()

        return [
            dict(
                page=p.number + 1,
                text=hashlib.sha256(p.get_text().encode("utf-8")).hexdigest(),
                rgb100=rgb(p, 100),
                rgb200=rgb(p, 200),
            )
            for p in pdf
        ]


def build_info(folder, label, source):
    log = folder / f"tex_build_{label}.log"
    lines = log.read_text(encoding="utf-8").splitlines()

    def field(prefix):
        found = [s[len(prefix) :] for s in lines if s.startswith(prefix)]
        require(len(found) == 1, "Missing or duplicate " + prefix + log.name)
        return found[0]

    require(lines[0] == "Clean build " + label, "Wrong build identifier")
    require(field("Source SHA-256: ") == source, "Source digest mismatch")
    require(field("Output file: ") == PDF, "Unexpected output filename")
    for n in (1, 2):
        require(field(f"Pass {n} exit: ") == "0", "Unsuccessful TeX pass")
    sha = field("Output SHA-256: ")
    require(field("Pass 2 PDF SHA-256: ") == sha, "Second pass digest mismatch")
    return dict(
        label=label,
        log=log.name,
        log_sha256=digest(log),
        bytes=int(field("Output bytes: ")),
        sha256=sha,
    )


def inspect(logs, fresh):
    source = digest(ROOT / "paper.tex")
    doc = ROOT / PDF
    evidence = [build_info(logs, label, source) for label in ("A", "B")]
    a, b = evidence
    require(
        (a["sha256"], a["bytes"]) == (b["sha256"], b["bytes"]),
        "The two build logs disagree on the output",
    )
    common = pages(doc)
    if fresh:
        paths = [logs / info["label"] / PDF for info in evidence]
        require(paths[0].read_bytes() == paths[1].read_bytes(), "Builds differ")
        for path, info in zip(paths, evidence):
            require(
                digest(path) == info["sha256"] and path.stat().st_size == info["bytes"],
                "Output does not match log for " + info["label"],
            )
            require(
                pages(path) == common, "Text or rendered pixels differ in " + str(path)
            )
    return dict(
        pymupdf=fitz.VersionBind,
        mupdf=fitz.VersionFitz,
        source_sha256=source,
        distributed=dict(file=PDF, bytes=doc.stat().st_size, sha256=digest(doc)),
        builds=evidence,
        pages=common,
    )


def main():
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--record":
        # Maintainer mode. Generate the record only after checking both PDFs.
        print(json.dumps(inspect(Path(args[1]), True), indent=2))
        return
    visual = len(args) == 2 and args[0] == "--visual"
    if visual:
        args = args[1:]
    elif len(args) > 1 or (args and args[0].startswith("--")):
        raise SystemExit(
            "Usage: python3 -B code/pdf_check.py [[--visual] BUILD_DIRECTORY]"
        )
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    require(
        inspect(RESULTS, False) == record,
        "Distribution or log mismatch. Check renderer versions.",
    )
    print("Verified paper.tex, both archived logs and the distributed PDF (13 pages).")
    print("Verified profiles, cubic parameters, sign nodes, real embeddings and both totals.")
    print(
        "All 13 text digests and RGB digests at 100 and 200 dpi agree with the record."
    )
    print(
        "Verified the complete replay line on page 13. All 12 malformed examples rejected."
    )
    if args:
        fresh = inspect(Path(args[0]), True)
        actual = fresh["builds"][0]["sha256"]
        target = record["builds"][0]["sha256"]
        print("Fresh builds A and B are byte-identical.")
        print(
            "Extracted text and RGB pixels at 100 and 200 dpi match the distribution on all 13 pages."
        )
        print("Recorded TeX SHA-256:", target)
        print("New build SHA-256:   ", actual)
        if actual != target:
            print("Archived binary comparison: DIFFERENT.")
            if visual:
                print("Visual comparison only. No archived binary match is claimed.")
                return
            raise SystemExit(
                "Strict comparison failed. Check the TeX version, packages and fonts."
            )
        print("Both new builds match the recorded TeX output byte for byte.")


if __name__ == "__main__":
    main()
