"""Check the numbered displays and deposit fields of the GST v3.78 preprint."""
import re

from rebuild import ROOT, PDF  # also limits address space
import fitz


def require(test, message):
    if not test:
        raise SystemExit(message)


def displays(text):
    """Discard prose inside text commands and normalize spacing and macros."""
    out = []
    for match in re.finditer(r'(?<!\\)\\\[(.*?)\\\]', text, re.S):
        formula = match[1]
        tag = re.search(r'\\tag\{(\d+)\}', formula)
        if not tag:
            continue
        formula = formula.replace(r'\operatorname{ord}', r'\ord')
        formula = re.sub(r'\\text\{[^}]*\}', 'TEXT', formula)
        formula = formula.replace(r'\ TEXT', 'TEXT')
        out.append((int(tag[1]), ''.join(formula.split())))
    require([i for i, f in out] == list(range(1, 30)), "Tag sequence changed")
    return out


def main():
    tex, proof, fields = [(ROOT / name).read_text(encoding="utf-8")
                          for name in ("paper.tex", "PROOF_ja.md", "ZENODO.md")]
    require(displays(tex) == displays(proof), "Numbered displays differ")
    print("Matching numbered formulas after notation and prose normalization: 29/29.")
    doi = ["10.5281/zenodo." + n for n in
           ("25326522", "25325991", "25326340", "25326380")]
    orcid = "0009-0003-9273-9813"
    head, title, desc, keywords, refs = re.split(r"\n\n## \w+\n\n", fields.strip())
    require(re.findall(r"^## (.*)$", fields, re.M) ==
            ["Title", "Description", "Keywords", "References"], "Field order")
    require(head.splitlines() == [
        "Version: v3.78", "Publication date: 2026-12-18", "Resource type: Preprint",
        "DOI: " + doi[0], "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
        "ORCID: " + orcid], "Identification")
    require(desc and title and len(keywords.split(', ')) == 7, "Empty field or keywords")
    for text in (tex.split(r"\begin{document}")[-1], proof, fields):
        require(re.findall(r"10\.5281/zenodo\.\d+", text) == doi, "DOI order")
    require(proof.rstrip().endswith(refs), "Reference list in PROOF_ja.md")
    bib = tex.split(r"\subhead{References}")[1]
    for n, item in enumerate(refs.splitlines(), 1):
        require(item.startswith(f"{n}. "), "Reference numbering")
        body = item[3:].split("DOI ")[0].replace(" — ", " --- ")
        require("["+str(n)+"] "+body+r"\bref{"+doi[n]+"}" in bib, "Reference text")
    print("Deposit fields in order. Reference texts and DOI order agree.")
    with fitz.open(ROOT / PDF) as pdf:
        meta = pdf.metadata
        require((meta["title"], meta["author"], meta["subject"], meta["keywords"]) ==
                (title, "Koji Okino", "DOI " + doi[0], keywords), "PDF metadata")
        targets = [l.get("uri") for p in pdf for l in p.get_links()]
        require(targets == ["https://orcid.org/" + orcid] +
                ["https://doi.org/" + d for d in doi], "Link targets")
        require(len(pdf) == 12 and all("PREPRINT" in p.get_text() and "DRAFT" not in p.get_text()
                                       for p in pdf),
                "Page headers")
        fonts = {entry[0] for p in pdf for entry in p.get_fonts()}
        require(fonts and all(pdf.extract_font(f)[-1] for f in fonts), "Missing font data")
        print("PDF metadata and 5 link targets verified. PREPRINT headers: 12/12.")
        print("Embedded fonts:", len(fonts))


if __name__ == "__main__":
    main()
