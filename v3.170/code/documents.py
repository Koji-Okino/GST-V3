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
assert len(eq)==74 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert [re.findall(r"\\tag\{(\d+)\}",e) for e in eq]==[[str(i)] for i in range(1,75)]
assert len(ja.splitlines())==883
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
head,title,desc,keywords,ref=re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\subhead{Keywords}",1)[0].strip()==desc
refs=ref.splitlines()
assert len(refs)==5
for k,(entry,version,record) in enumerate(zip(refs,("169","168","167","166","165"),("25687367","25687352","25687317","25687292","25687252")),1):
    assert entry.startswith(f"{k}. Okino, K. (2026). Generative Structural Theory v3.{version} ") and entry in ja
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+record and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.170\nPublication date: 2026-12-29\nResource type: Preprint\nDOI: 10.5281/zenodo.25687394\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,7)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==7
assert re.findall(r"^## (\d+)",ja,re.M)==list("1234567")
assert re.findall(r"^\*\*定理(\d+)\*\*",ja,re.M)==list("123456")
readme=(root/"README.md").read_text(encoding="utf8")
assert title in readme and "DOI 10.5281/zenodo.25687394" in readme
assert "at most one geometric completion" in tex and "at most four affine unknowns" in tex
assert r"\mathcal O(g-A)" in eq[4] and r"d\theta(p_t,\delta p)=0" in eq[6]
assert "-9(A+1)" in eq[15] and "1508005199630461862592204" in tex
assert r"\gcd(\Phi,\Psi)=1" in eq[71] and "3080" in eq[71] and "10009" in eq[71]
assert all(x in eq[72] for x in ("49644","40352","49579","40310","20890","20852"))
assert "2004+1+11=2016" in eq[73]
lines=(root/"results/six170.log").read_text(encoding="ascii").splitlines()[3:-1]
assert len(lines)==11
for line in lines:
    j,pair,*v=line.split()
    assert "&".join([j,*pair,*v[:-1]]) in eq[41] and v[-1]=="1"
with (root/"results/choices170.tsv").open(encoding="ascii",newline="") as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
assert len(rows)==2016 and len({r["profile"] for r in rows})==196
assert {r["bound170"] for r in rows}=={"1"}
assert sorted(int(r["row168"]) for r in rows if r["bound169"]!=r["bound170"])==[1,2,3,4,6,7,8,9,11,13,14,15]
for path in root.rglob("*"):
    if path.is_file() and path.suffix!=".pdf":
        assert not any(ord(c)<32 and c not in "\n\t" for c in path.read_text(encoding="utf8"))
# Pins on source documents and inherited inputs also catch joint edits.
pins={
    "PROOF_ja.md": "089876f41eef93ec2a282c71cf2c3f71759d6e699f38e7893965d108a9b8d88a",
    "ZENODO.md": "368ec7711f519547c1b915bd08f33a9bdd222bc3fe0ecde5d64d6625fe92744a",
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
    "paper.tex": "cd6d69c602725904c69da503aeafd8d89365bb0ab79a5dfa4a16019a59c1f3e4",
    "results/choices165.tsv": "5066bd14c61358c417b1853db62329f1b16b4069477c3ede48f057d2f7334404",
    "results/choices166.tsv": "546f806fb280d2ae12b2a8150c81e93e1ae5193a27b60406e403696890603930",
    "results/choices167.tsv": "c5a04abab827cfccdfae99ba4c26f35fbd22eda2cae8a42962a940c4ed58abdc",
    "results/choices169.tsv": "545518c64b093cd40ebac2fbf166fa977698f1bb4e2027fae86add88822299da",
    "results/lifts168.tsv": "a9064c911093e7899cb147bdc0b8cefdddc339213414a6d244c217904700cb04"
}
assert len(pins)==19
for n,h in pins.items():
    assert sha256((root/n).read_bytes()).hexdigest()==h, n
print("74 bilingual displays, 883 Japanese lines, metadata, 5 references and 16 inherited files verified.")

def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 40
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25687394"
        assert [e[2] for e in pdf.get_toc()] == [2, 8, 11, 15, 24, 26, 39]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25687394",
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
            and "29 December 2026" in page
            and "v3.170" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("29 December 2026") for p in pages] == [2] + [1] * 39
        assert "".join(desc.split()) in "".join(pages[0].split())
        raw="\n".join(pages)
        assert raw.count("(")==raw.count(")")==448
        assert all(p.count("(")==p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$",raw)
        dense=["".join(x.split()) for x in pages]
        for k,i in enumerate((2,8,11,15,24,26),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "9614964440352" in dense[-2] and "392choices" in dense[-2]
        assert "000001222222122" in dense[25] and "3080" in dense[37]
        assert "1508005199630461862592204" in dense[10]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 75))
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
pdf_name = "GST_v3.170_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "40 pages, 7 sections, 74 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "23916f76d1c336e3325e522da9a6b9e44724a7c9e8fda2529a0e43e6d956f910"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
