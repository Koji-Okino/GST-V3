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
assert len(eq)==84 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert [re.findall(r"\\tag\{(\d+)\}",e) for e in eq]==[[str(i)] for i in range(1,85)]
assert len(ja.splitlines())==876
assert "2EM/T=f-g-U+R" in eq[69]
ratios = (r"M/E=3(f-g-U+R)/\Delta", r"u/E=6(\phi_x-\phi_y)/\Delta",
          r"v/E=6(\psi_w-\psi_z)/\Delta")
assert all(r in tex and r in ja for r in ratios)
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
head,title,desc,keywords,ref=re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\subhead{Keywords}",1)[0].strip()==desc
refs=ref.splitlines()
assert len(refs)==4
for k,(entry,version,record) in enumerate(zip(refs,("168","167","166","165"),("25687352","25687317","25687292","25687252")),1):
    assert entry.startswith(f"{k}. Okino, K. (2026). Generative Structural Theory v3.{version} ") and entry in ja
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+record and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.169\nPublication date: 2026-12-28\nResource type: Preprint\nDOI: 10.5281/zenodo.25687367\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,6)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==6
assert re.findall(r"^## (\d+)",ja,re.M)==list("123456")
assert re.findall(r"^\*\*定理(\d+)\*\*",ja,re.M)==list("12345")
readme=(root/"README.md").read_text(encoding="utf8")
assert title in readme and "DOI 10.5281/zenodo.25687367" in readme
assert "degree at least 32" in tex and "59 and 66 respectively" in tex
assert "2004 of the 2016" in tex and "at most 64 labelled tuples" in tex
assert r"d(26)\le59" in eq[23] and r"d(29)\le66" in eq[23]
assert r"\le&6&4&6" in eq[28] and "382725" in eq[40] and "163932" in eq[40]
assert "159&84&61&40&19&4&0" in eq[40]
assert all(c in eq[82] for c in ("49644","40352","49579","40310","20890","20852"))
log=(root/"results/hermite169.log").read_text(encoding="ascii").splitlines()[2:-1]
for x,y in zip(log[::2],log[1::2]):
    A,B=x.split(),y.split()
    assert A[0]==B[0] and A[1]=="3" and B[1]=="-3"
    assert r"\mathrm{"+A[0]+"}&"+"&".join(A[2:]+B[2:]) in eq[21]
with (root/"results/choices169.tsv").open(encoding="ascii", newline="") as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
assert Counter(r["bound169"] for r in rows)=={"1":2004,"2":12}
assert sorted(int(r["row168"]) for r in rows if r["bound169"]!=r["bound167"])==[5,10,12,16,17,18]
for path in root.rglob("*"):
    if path.is_file() and path.suffix!=".pdf":
        assert not any(ord(c)<32 and c not in "\n\t" for c in path.read_text(encoding="utf8"))
# Pins on source documents and inherited inputs also catch joint edits.
pins={
    "PROOF_ja.md": "b49968cd920619135323a875f6c8c650a934278b990a4d7e7f609aaee6fdb7b2",
    "ZENODO.md": "5b5ffa63b1c7f5b48ef6a22c7927da2e3650d7229a2722a4aaaf15dbd55ee9d4",
    "data/allocations152.txt": "7e8b1a3e25d50be17c08e79bd913d04e298fca09031f3f1efe3e030de1e33867",
    "data/frames161.txt": "236b9fb7727b95bc5c648f851616e5e4e46f040f8b826d2aa922fd37fffcf103",
    "data/minimum153.txt": "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee",
    "data/minimum158.txt": "5442d987fb14e7b38cbbb27617cbdf457fa029e711719cefd29d7a135ef41023",
    "data/minimum159.txt": "65072660161e351dc5ba08d379de0eeae26df64fae7c3c3dca13bbbe7f93f40e",
    "data/minimum160.txt": "3e264e5f6c3319e7cef9d140e95cb3349c5daa67659bcdfa032bac2512dab889",
    "data/minimum161.txt": "cd3df3bedfc22a230cda85ffaffb3ab1b13d93bda0e8ed4ee7bee546b55942ef",
    "data/minimum162.txt": "037e57b45f8513dffeb2695271973bbbb26241cf1bca73d37a0a037d3b7b1756",
    "data/minimum163.txt": "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e",
    "data/pencils152.txt": "38033fbb62b0b2e0d419efdc98e798f1916a9999b42b03862c3305f51f72e7d7",
    "data/trace161.txt": "73ac237988e1f7a4be18dd5ef7158e608253280791b29d2ed18d49e58e58ce0a",
    "paper.tex": "21df9901b9f4996e6b2d60143ef80168124fcbb458c46386317319032be40486",
    "results/choices165.tsv": "5066bd14c61358c417b1853db62329f1b16b4069477c3ede48f057d2f7334404",
    "results/choices166.tsv": "546f806fb280d2ae12b2a8150c81e93e1ae5193a27b60406e403696890603930",
    "results/choices167.tsv": "c5a04abab827cfccdfae99ba4c26f35fbd22eda2cae8a42962a940c4ed58abdc",
    "results/lifts168.tsv": "a9064c911093e7899cb147bdc0b8cefdddc339213414a6d244c217904700cb04",
}
assert len(pins)==18
for n,h in pins.items():
    assert sha256((root/n).read_bytes()).hexdigest()==h, n
print("84 bilingual displays, 876 Japanese lines, metadata, 4 references and 15 inherited files verified.")

def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 32
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25687367"
        assert [e[2] for e in pdf.get_toc()] == [2, 6, 10, 17, 24, 31]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25687292",
            "https://doi.org/10.5281/zenodo.25687252",
            "https://doi.org/10.5281/zenodo.25687367",
            "https://doi.org/10.5281/zenodo.25687352",
            "https://doi.org/10.5281/zenodo.25687317",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.169" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 31
        assert "".join(desc.split()) in "".join(pages[0].split())
        raw="\n".join(pages)
        assert raw.count("(")==raw.count(")")==416
        assert all(p.count("(")==p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$",raw)
        dense=["".join(x.split()) for x in pages]
        for k,i in enumerate((4,6,10,17,24),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "2EM/T=f−g−U+R" in dense[25]
        assert "M/E=3(f−g−U+R)/" in dense[29]
        assert "9614964440352" in dense[-2] and "392choices" in dense[-2]
        assert "382725" in dense[14] and "163932" in dense[14]
        assert "2004ofthe2016" in dense[16] and "000001222222122" in dense[23]
        assert "python -B code/iv169.py --int64" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 85))
        )
        assert [z.strip() for z in pages[-1].splitlines() if "replay.py" in z] == [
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
pdf_name = "GST_v3.169_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "32 pages, 6 sections, 84 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "52af4e63ce5ffae2972faec0a5f3a4dff93d5e94f046deb22175b79ce5e31e4b"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
