"""Check the numbered displays, bibliographic fields and PDF in GST v3.82."""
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
        if not tags:
            clean = ''.join(formula.replace(r'\operatorname{ord}', r'\ord').split())
            assert clean == r'\ord_p(K_k-K_l)=\ord_p((A/2)(f_k-f_l))=r_p-1.'
            out.append((0,clean))
            continue
        tag, = tags
        for long, short in ((r'\operatorname{rad}', r'\rad'),
                            (r'\operatorname{sgn}', r'\sgn'),
                            (r'\operatorname{res}', r'\res'),
                            (r'\varepsilon', r'\ee')):
            formula = formula.replace(long, short)
        # Remove prose inside text commands only.
        formula = re.sub(r'\\text\{[^}]*\}', 'TEXT', formula)
        out.append((int(tag), ''.join(formula.split())))
    assert [i for i, f in out] == list(range(1, 18)) + [0] + list(range(18, 24))
    return out


def main():
    tex, proof, fields = [(ROOT / name).read_text(encoding="utf-8")
                          for name in ("paper.tex", "PROOF_ja.md", "ZENODO.md")]
    assert displays(tex) == displays(proof)
    assert "an arc with one U end must have two." in tex
    assert "一方の端が U なら他方も必ず U である。" in proof
    assert "確定版　2026年12月19日" in proof
    for page, section in [(90, "3.2"), (91, "3.5")]:
        assert f"[3, p.~{page}, Section {section}" in tex
        assert f"[3, {page}頁、第{section}節" in proof
    print("Both versions contain the two-U-end implication and the page references to sections 3.2 and 3.5.")
    assert len(re.findall(r"^## \d+.", proof, flags=re.M)) == 10
    print("Matching numbered formulas after notation and prose normalization: 23/23. Outside order formula: 1/1.")
    doi = ["10.5281/zenodo." + n for n in ("25327115", "25316015", "25326831")]
    ext = "https://doi.org/10.1007/978-3-030-52200-1_8"
    orcid = "0009-0003-9273-9813"
    head, title, desc, keywords, refs = re.split(r"\n\n## \w+\n\n", fields.strip())
    assert re.findall(r"^## (.*)$", fields, re.M) == [
        "Title", "Description", "Keywords", "References"]
    assert head.splitlines() == [
        "Version: v3.82", "Publication date: 2026-12-19", "Resource type: Preprint",
        "DOI: " + doi[0], "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
        "ORCID: " + orcid]
    assert len(desc.split("\n\n")) == 3 and title and len(keywords.split(', ')) == 7
    assert len(refs.splitlines()) == 3 and proof.rstrip().endswith(refs)
    for text in (tex.split(r"\begin{document}")[-1], proof, fields):
        assert re.findall(r"10\.5281/zenodo\.\d+", text) == doi
        assert ext in text
    bib = tex.split(r"\subhead{References}")[1]
    for n, item in enumerate(refs.splitlines(), 1):
        assert item.startswith(f"{n}. ")
        if n < 3:
            body = item[3:].replace(" — ", " --- ").replace("DOI "+doi[n], r"\bref{"+doi[n]+"}")
        else:
            assert item.endswith(ext)
            body = item[3:].removesuffix(" "+ext).replace("–", "--")
            body += r"\newline\mbox{\href{"+ext+"}{"+ext.replace('_',r'\_')+"}}"
        assert "["+str(n)+"] "+body+r"\par" in bib
    print("Deposit fields in order. All three reference texts, identifiers and DOI order agree.")
    with fitz.open(ROOT / PDF) as pdf:
        meta = pdf.metadata
        assert (meta["title"], meta["author"], meta["subject"], meta["keywords"]) == (
            title, "Koji Okino", "DOI " + doi[0], keywords)
        targets = [l.get("uri") for p in pdf for l in p.get_links()]
        assert targets == ["https://orcid.org/" + orcid]+["https://doi.org/" + d for d in doi]+[ext]
        assert len(pdf) == 12
        for p in pdf:
            assert all(word in p.get_text() for word in ("v3.82", "PREPRINT", "19 December 2026"))
        titles = re.findall(r"\\sect\{([^}]+)\}", tex)
        assert len(titles) == 10
        assert pdf.get_toc() == [[1, name, n] for name, n in zip(titles, [*range(2, 11), 12])]
        fonts = {entry[0] for p in pdf for entry in p.get_fonts()}
        assert fonts and all(pdf.extract_font(f)[-1] for f in fonts)
        print("PDF metadata, 5 link targets, 10 bookmarks and all 12 running heads verified.")
        print("Embedded fonts:", len(fonts))


if __name__ == "__main__":
    main()
