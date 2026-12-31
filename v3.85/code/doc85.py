"""Check the numbered displays, bibliographic fields and PDF in GST v3.85."""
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
        for long, short in ((r'\varphi', r'\ph'),
                            (r'\operatorname{sgn}', r'\sgn'),
                            (r'\operatorname{res}', r'\res'),
                            (r'\mathrm{d}', r'\dd'), (r'\varepsilon', r'\ee')):
            formula = formula.replace(long, short)
        # Remove prose inside text commands only.
        formula = re.sub(r'\\text\{[^}]*\}', 'TEXT', formula)
        out.append((int(tag), ''.join(formula.split())))
    assert [i for i, f in out] == list(range(1, 54))
    return out


def main():
    tex, proof, fields = [(ROOT / name).read_text(encoding="utf-8")
                          for name in ("paper.tex", "PROOF_ja.md", "ZENODO.md")]
    assert displays(tex) == displays(proof.replace(r"\operatorname{ord}",r"\ord").replace(r"\mathbb R", r"\R"))
    assert len(re.findall(r"^## \d+.", proof, flags=re.M)) == 14
    print("Matching numbered formulas after notation and prose normalization: 53/53.")
    doi = ["10.5281/zenodo." + n for n in ("25327483", "25327224")]
    orcid = "0009-0003-9273-9813"
    head, title, desc, keywords, refs = re.split(r"\n\n## \w+\n\n", fields.strip())
    assert re.findall(r"^## (.*)$", fields, re.M) == [
        "Title", "Description", "Keywords", "References"]
    assert head.splitlines() == [
        "Version: v3.85", "Publication date: 2026-12-19", "Resource type: Preprint",
        "DOI: " + doi[0], "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
        "ORCID: " + orcid]
    assert proof.splitlines()[2].strip() == '\u78ba\u5b9a\u7248\uff08\u30d7\u30ec\u30d7\u30ea\u30f3\u30c8\uff09\u30002026\u5e7412\u670819\u65e5'
    assert "58v ≤ 135n − 32" in desc and "1/3538" in desc and "v ≤ 2n" in desc
    for token in ["560t^2-1064t+473", "626382490t^2-62638249t-480249", "4,630"]:
        assert token in tex and token in proof
    assert len(desc.split("\n\n")) == 3 and title and len(keywords.split(', ')) == 7
    assert len(refs.splitlines()) == 1 and proof.rstrip().endswith(refs)
    for text in (tex.split(r"\begin{document}")[-1], proof, fields):
        assert re.findall(r"10\.5281/zenodo\.\d+", text) == doi
    bib = tex.split(r"\subhead{Reference}")[1]
    for n, item in enumerate(refs.splitlines(), 1):
        assert item.startswith(f"{n}. ")
        body = item[3:].replace(" — ", " --- ").replace("DOI "+doi[n], r"\bref{"+doi[n]+"}")
        assert "["+str(n)+"] "+body+r"\par" in bib
    print("Deposit fields in order. Reference text, identifiers and DOI order agree.")
    with fitz.open(ROOT / PDF) as pdf:
        meta = pdf.metadata
        assert (meta["title"], meta["author"], meta["subject"], meta["keywords"]) == (
            title, "Koji Okino", "DOI " + doi[0], keywords)
        targets = [l.get("uri") for p in pdf for l in p.get_links()]
        assert targets == ["https://orcid.org/" + orcid]+["https://doi.org/" + d for d in doi]
        assert len(pdf) == 15
        for p in pdf:
            assert all(word in p.get_text() for word in ("v3.85", "PREPRINT", "19 December 2026"))
            assert "DRAFT" not in p.get_text().upper()
        titles = re.findall(r"\\sect\{([^}]+)\}", tex)
        assert len(titles) == 14
        assert pdf.get_toc() == [[1, name, n] for name, n in zip(titles, range(2, 16))]
        fonts = {entry[0] for p in pdf for entry in p.get_fonts()}
        assert fonts and all(pdf.extract_font(f)[-1] for f in fonts)
        print("PDF metadata, 3 link targets, 14 bookmarks and all 15 running heads verified.")
        print("Embedded fonts:", len(fonts))


if __name__ == "__main__":
    main()
