import limit
import argparse
from collections import Counter
import csv
import re
import pymupdf as fitz
from pathlib import Path
from hashlib import sha256

root = Path(__file__).resolve().parents[1]
tex, ja, meta = [
    (root / n).read_text(encoding="utf8")
    for n in ["paper.tex", "PROOF_ja.md", "ZENODO.md"]
]
eq = re.findall(r"\\\[\n(.*?)\n\\\]", tex, re.S)
assert len(eq)==59 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert [re.findall(r"\\tag\{(\d+)\}",e) for e in eq]==[[str(i)] for i in range(1,60)]
assert len(ja.splitlines())==626
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
head,title,desc,keywords,ref=re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\subhead{Keywords}",1)[0].strip()==desc
refs=ref.splitlines()
assert len(refs)==7
for k,(entry,version,record) in enumerate(zip(refs,("170","169","168","167","166","165","159"),("25687394","25687367","25687352","25687317","25687292","25687252","25656491")),1):
    assert entry.startswith(f"{k}. Okino, K. (2026). Generative Structural Theory v3.{version} ") and entry in ja
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+record and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.171\nPublication date: 2026-12-29\nResource type: Preprint\nDOI: 10.5281/zenodo.25707328\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,8)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==7
assert re.findall(r"^## (\d+)",ja,re.M)==list("1234567")
assert re.findall(r"^\*\*\u5b9a\u7406(\d+)\*\*",ja,re.M)==list("1234567")
readme=(root/"README.md").read_text(encoding="utf8")
assert title in readme and "DOI 10.5281/zenodo.25707328" in readme
assert "at most twelve geometric completions" in tex and "For 1135 choices" in tex
assert r"\deg R_0\le g+E-6" in eq[51] and "3g-6" in eq[57]
assert "3364911391995496947" in tex and "174480" in tex
def table(n):
    with (root / ("results/"+n+".tsv")).open(encoding="ascii",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
rows=table("five171")
assert len(rows)==len({(r["profile"],r["observed"]) for r in rows})==5166
assert {r["profile"] for r in rows}=={r["profile"] for r in table("choices170")}
assert all(int(r["bound"])==max(int(r["r"+str(j)]) for j in (3,4,5)) for r in rows)
for k in ("7","8","9","all"):
    c=Counter(int(r["bound"]) for r in rows if k=="all" or sum(int(u)>=2 for u in r["profile"])==int(k))
    assert "&".join(str(c[i]) for i in (1,2,4,6,8,12))+"&"+str(sum(c.values())) in eq[18]
order=table("order171")
assert len(order)==128 and len({(x["graph"],x["parity"]) for x in order})==128
labels="1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()
observations=[r["observed"].split(",") for r in rows]
assert all(len(set(x))==len(x)==5 and x==sorted(x) for x in observations)
assert sum(x!=sorted(x,key=labels.index) for x in observations)==240
assert "240 rows" in readme
assert "3,364,911,391,995,496,947" in readme
assert "3364911391995496947" in ja and "22\u884c3\u5217\u307e\u305f\u306f23\u884c5\u5217" in ja
assert r"22\times3" in tex and r"23\times5" in tex
assert "\u78ba\u5b9a\u7248" in ja and "GST_v3.171_EN.pdf" in readme
assert "GST_v3.171_distribution.zip" in readme
local=table("local171")
assert len(local)==17
assert [(x["graph"],x["source_positive"]) for x in local] == [
    (x["graph"],x["positive"]) for x in table("charts170")]
changed=[(x["graph"],x["source_positive"],x["positive"]) for x in local
         if x["source_positive"] != x["positive"]]
assert changed == [("I","01112","01121"),("I","10112","10121"),("I","11112","11121")]
for _,old,new in changed:
    assert all(old in t and new in t for t in (readme,tex,ja))
assert sum(int(x["bound"]) for x in local)==3364911391995496947
for x in local:
    assert max(int(x[t]) for t in ("125","135","145","235","245","345"))==int(x["M"])
    frame=[int(x[t]) for t in ("zero","one","infinity")]
    assert len(set(frame))==3 and all(x["positive"][i-1]=="1" for i in frame)
for graph in ("I","III","IV"):
    rr=[x for x in table("local171") if x["graph"]==graph]
    assert all(int(x["bound"])==int(x["d"])**int(x["r"])*int(x["M"])**(7-int(x["r"])) for x in rr)
    r,={x["r"] for x in rr}
    key="&".join([r,str(max(int(x["M"]) for x in rr)),str(sum(int(x["bound"]) for x in rr))])
    assert key in eq[35]
for line in (root/"results/unknown171.log").read_text("ascii").splitlines()[1:7]:
    assert "&".join(line.split()) in eq[24]
for path in root.rglob("*"):
    if path.is_file() and path.suffix!=".pdf":
        assert not any(ord(c)<32 and c not in "\n\t" for c in path.read_text(encoding="utf8"))
# Pins on source documents and inherited inputs also catch joint edits.
pins={
    "paper.tex": "8ea38a3a1aa5d74f869f19154f355b2b3ec4a0db8f8feca6602a1bfc432eb484",
    "PROOF_ja.md": "c615c38968b26e4929e4f690c9d781d85934433e5e417e7f5b917d04c20c866b",
    "ZENODO.md": "de95ebe4311aad9f73b98f5c3e0689125ed2522bc452902eae0acc22e7c9c5f8",
    "results/choices170.tsv": "c0c57a5b88efe649a82504c007471e09493bd7a1c929bc99c67bcf9c6e87a87f",
    "results/charts170.tsv": "5b3248729b83eae9c853fd508d5a5ab732b8e430d852597520312e7f0a941ea9",
    "data/minimum163.txt": "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e",
}
for n,h in pins.items():
    assert sha256((root/n).read_bytes()).hexdigest()==h, n
print("59 bilingual displays, 626 Japanese lines, metadata, 7 references and 3 inherited inputs verified.")

def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 37
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25707328"
        assert [e[2] for e in pdf.get_toc()] == [2, 10, 15, 20, 25, 31, 36]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25707328",
            "https://doi.org/10.5281/zenodo.25687292",
            "https://doi.org/10.5281/zenodo.25687252",
            "https://doi.org/10.5281/zenodo.25687367",
            "https://doi.org/10.5281/zenodo.25687352",
            "https://doi.org/10.5281/zenodo.25687317",
            "https://doi.org/10.5281/zenodo.25687394",
            "https://doi.org/10.5281/zenodo.25656491",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "29 December 2026" in page
            and "v3.171" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("29 December 2026") for p in pages] == [2] + [1] * 36
        assert "".join(desc.split()) in "".join(pages[0].split())
        raw="\n".join(pages)
        assert raw.count("\u230a")==raw.count("\u230b")==2
        assert raw.count("(")==raw.count(")")==266
        assert all(p.count("(")==p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$",raw)
        dense=["".join(x.split()) for x in pages]
        for k,i in enumerate((2,10,16,20,25,31,35),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "3364911391995496947" in dense[19]
        assert "22\xd73" in dense[19] and "23\xd75" in dense[19]
        assert all(old in dense[23] and new in dense[23] for _,old,new in changed)
        for g in ("I","III","IV"):
            assert str(sum(int(x["bound"]) for x in local if x["graph"]==g)) in dense[23]
        assert "000001222222122" in dense[24]
        assert "174480" in dense[13] and "36/31" in dense[12]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 60))
        )
        assert [z.strip() for z in pages[-2].splitlines() if "replay.py" in z] == [
            "python -B code/replay.py --full"
        ]
        return [
            (
                p.get_text(),
                *[sha256(p.get_pixmap(dpi=dpi).samples).digest() for dpi in (100, 200)],
            )
            for p in pdf
        ]


parser = argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument(
    "--strict",
    action="store_true",
    help="Also verify the original two-pass TeX hash of each supplied build.",
)
parser.add_argument("builds", type=Path, nargs="*")
args = parser.parse_args()
if args.strict and not args.builds:
    parser.error("--strict requires at least one external TeX build")
pdf_name = "GST_v3.171_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "37 pages, 7 sections, 59 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "abae7bf8e85f72adee2474c04f55ea6a862a2f30696431b0129ac588131e482c"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
