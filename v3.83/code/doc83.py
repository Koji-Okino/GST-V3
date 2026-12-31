"""Check the numbered displays, bibliographic fields and PDF in GST v3.83."""
import re
from rebuild import ROOT, PDF  # apply the common address-space limit
import fitz

if not __debug__:
    raise RuntimeError("Run without -O")


def displays(text):
    out = []
    text = text.replace(r"\begin{equation*}", r"\[").replace(r"\end{equation*}", r"\]")
    for formula in re.findall(r'(?<!\\)\\\[(.*?)\\\]', text, re.S):
        tags = re.findall(r'\\tag\{(\d+)\}', formula)
        tag, = tags
        for long, short in ((r'\operatorname{rad}', r'\rad'),
                            (r'\operatorname{sgn}', r'\sgn'),
                            (r'\operatorname{res}', r'\res'),
                            (r'\varepsilon', r'\ee')):
            formula = formula.replace(long, short)
        # Remove prose inside text commands only.
        formula = re.sub(r'\\text\{[^}]*\}', 'TEXT', formula)
        out.append((int(tag), ''.join(formula.split())))
    assert [i for i, f in out] == list(range(1, 31))
    return out


def main():
    tex, proof, fields = [(ROOT / name).read_text(encoding="utf-8")
                          for name in ("paper.tex", "PROOF_ja.md", "ZENODO.md")]
    assert displays(tex) == displays(proof.replace(r"\operatorname{ord}",r"\ord").replace(r"\mathbb R", r"\R"))
    assert len(re.findall(r"^## \d+.", proof, flags=re.M)) == 9
    print("Matching numbered formulas after notation and prose normalization: 30/30.")
    doi = ["10.5281/zenodo." + n for n in ("25327168", "25315989", "25316015", "25326831", "25327115")]
    orcid = "0009-0003-9273-9813"
    head, title, desc, keywords, refs = re.split(r"\n\n## \w+\n\n", fields.strip())
    assert re.findall(r"^## (.*)$", fields, re.M) == [
        "Title", "Description", "Keywords", "References"]
    assert head.splitlines() == [
        "Version: v3.83", "Publication date: 2026-12-19", "Resource type: Preprint",
        "DOI: " + doi[0], "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
        "ORCID: " + orcid]
    assert len(desc.split("\n\n")) == 3 and title and len(keywords.split(', ')) == 7
    assert len(refs.splitlines()) == 4 and proof.rstrip().endswith(refs)
    for text in (tex.split(r"\begin{document}")[-1], proof, fields):
        assert re.findall(r"10\.5281/zenodo\.\d+", text) == doi
    bib = tex.split(r"\subhead{References}")[1]
    for n, item in enumerate(refs.splitlines(), 1):
        assert item.startswith(f"{n}. ")
        body = item[3:].replace(" — ", " --- ").replace("DOI "+doi[n], r"\bref{"+doi[n]+"}")
        assert "["+str(n)+"] "+body+r"\par" in bib
    print("Deposit fields in order. All four reference texts, identifiers and DOI order agree.")
    with fitz.open(ROOT / PDF) as pdf:
        meta = pdf.metadata
        assert (meta["title"], meta["author"], meta["subject"], meta["keywords"]) == (
            title, "Koji Okino", "DOI " + doi[0], keywords)
        targets = [l.get("uri") for p in pdf for l in p.get_links()]
        assert targets == ["https://orcid.org/" + orcid]+["https://doi.org/" + d for d in doi]
        assert len(pdf) == 10
        for p in pdf:
            assert all(word in p.get_text() for word in ("v3.83", "PREPRINT", "19 December 2026"))
        titles = re.findall(r"\\sect\{([^}]+)\}", tex)
        assert len(titles) == 9
        assert pdf.get_toc() == [[1, name, n] for name, n in zip(titles, range(2, 11))]
        fonts = {entry[0] for p in pdf for entry in p.get_fonts()}
        assert fonts and all(pdf.extract_font(f)[-1] for f in fonts)
        print("PDF metadata, 6 link targets, 9 bookmarks and all 10 running heads verified.")
        print("Embedded fonts:", len(fonts))


if __name__ == "__main__":
    main()
