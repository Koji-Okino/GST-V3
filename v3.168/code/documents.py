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
assert len(eq) == 60 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert [re.findall(r"\\tag\{(\d+)\}", e) for e in eq] == [[str(i)] for i in range(1,61)]

assert re.findall(r"^## (.*)$",meta,re.M) == ["Title","Description","Keywords","References"]
head,title,desc,keywords,ref = re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\subhead{Keywords}",1)[0].strip()==desc
refs=ref.splitlines()
assert len(refs)==3 and ref in ja
for k, (entry, version, record) in enumerate(zip(refs, ("167","166","165"), ("25687317","25687292","25687252")),1):
    assert entry.startswith(f"{k}. Okino, K. (2026). Generative Structural Theory v3.{version} ")
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+record and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.168\nPublication date: 2026-12-28\nResource type: Preprint\nDOI: 10.5281/zenodo.25687352\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,6)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==6
assert len(re.findall(r"^## [1-6]　",ja,re.M))==6
assert re.findall(r"^\*\*([^*]+)\*\*",ja,re.M)==["定理"+str(i) for i in range(1,6)]
assert len(ja.splitlines())==682 and "確定版　2026年12月28日" in ja
readme=(root/"README.md").read_text(encoding="utf8")
assert "GST_v3.168_distribution.zip" in readme
for word in ("10.5281/zenodo.25687352","0009-0003-9273-9813"):
    assert all(word in t for t in (meta,tex,ja))


def log(name):
    return (root / "results" / (name+".log")).read_text(encoding="utf8")

def records(k):
    path = root/"results"/("choices"+str(k)+".tsv")
    with path.open(encoding="ascii",newline="") as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    data={(r["profile"],r["observed"]):r for r in rows}
    assert len(data)==len(rows)==2016
    return data

early,old,now=map(records,(165,166,167))
assert early.keys()==old.keys()==now.keys()
assert sum(int(r["in_minimum163"]) for r in early.values())==392
for key,r in now.items():
    assert early[key]["upper_bound"]==old[key]["old_bound"]
    assert r["old_bound"]==old[key]["new_bound"]
    assert r["new_bound"]==("2" if r["reason"]=="eight_points_open" else "1")
    if early[key]["in_minimum163"]=="1":
        assert r["new_bound"]=="1"
assert Counter((r["old_bound"],r["new_bound"])for r in now.values())=={
    ("1","1"):1947,("2","1"):51,("2","2"):18}
assert len({p for p,o in now})==196
assert len({p for (p,o),r in now.items() if r["new_bound"]=="2"})==18
def table(k):
    return "".join(eq[k-1].split())
for n,values in {
    6: [r"6\binom{p}{q}'=",r"-2\Omega_i-\Omega_j&\Omega_j-\Omega_k",
        r"\Omega_j-\Omega_i&-\Omega_j-2\Omega_k",r"+3RI_2"],
    9: ["2s_T+", r"\lfloor(12A-23)/10\rfloor"],
    10: ["&5&2&5&2","&3&2&0&0","&4&3&4&3","&4&1&0&0",
         "&10&2&10&2","&3&1&0&0","&7&3&7&3","&10&3&0&0"],
    14: ["C^2+D_1^2=E^2"],
    17: ["a'b-ab'"+r"\simUP_i"],
    18: ["21112&9&-","31111&10&0","12211&8&3","21211&9&-","31111&10&1",
         "11222&9&-","21122&10&1","12212&9&-","21212&10&2","22211&10&0"],
    19: ["21122&P_{23}P_{45}","21212&P_{23}P_{45}"],
    23: ["961a^2+5482a-14759","123008a^2+1709171a+445568","491a+128b+128"],
    26: ["107&1&231","169&1&19","138&277&44","266&103&44"],
    31: [r"659\times515", "10007", "M_*=515"],
    32: [r"n\ge26",r"d\le52"],
    36: [r"D_7\simP_aP_b",r"\degD_7=2",r"\operatorname{disc}D_7\ne0"],
    37: ["1&0&2","2&1&11","3&1&3","4&1&2"],
    39: [r"R_1H_2-R_2H_1\simD_*"],
    40: [r"H_L(x)=R_L(x)\lambda_a(q(x))"],
    41: ["000001222222122","000002221221222","12534","23451"],
    45: [r"-2hR+iU",r"-jR+2hU",r"-(h/3+tK/2)R+iU"],
    47: ["14,46,164,243","140,178,183,248","&45","&342"],
    51: [r"\ell_Y(t)=\big((L_Y)_2,-(L_Y)_1,t[p_V,L_Y]\big)",
         r"L_R=-2hR+iU",r"L_U=-jR+2hU"],
    56: ["720","B^{76}(C/B)^{68}E^{10}"],
    59: [r"2\cdot76+4\cdot68+6\cdot10=484"],
    60: [r"\text{real}&961&49644&40352",r"\text{real,atleastsevenheavy}&196&20890&15066",
         r"\text{rational}&939&49579&40310",r"\text{rational,atleastsevenheavy}&188&20852&15050"]
}.items():
    assert all(u in table(n) for u in values),n
# Check each statement independently of the corresponding displays.
theorems_en = [v for v in tex.splitlines() if v.startswith(r"\panel{\key{Theorem ")]
theorems_ja = [v for v in ja.splitlines() if v.startswith("**定理")]
assert len(theorems_en) == len(theorems_ja) == 5
for e, j, en, jp in zip(theorems_en, theorems_ja, [
    (r"\lfloor(12A-23)/10\rfloor", r"3e_{ij}\le a_i+a_j+r_i+r_j-2"),
    ("$A+a_i$ is even", "both split factors without real projective roots", "row I is impossible in degree 23"),
    (r"$g=2$ implies $n\ge26$", r"$d\le52$ for $n=23$"),
    ("18 unresolved choices", "single quadratic equation", "two conjugate completions"),
    ("at most two for the disjoint pairs D", "at most three for the adjacent pairs A"),
], [
    (r"\lfloor(12A-23)/10\rfloor", r"3e_{ij}\le a_i+a_j+r_i+r_j-2"),
    ("$A+a_i$ は偶数", "ともに実射影根を持たない", "次数23のI型は存在しない"),
    (r"$g=2$ ならば $n\ge26$", r"次数23では $d\le52$"),
    ("未決定18選択", "一つの二次方程式", "共役な二補完"),
    ("共通ラベルのない D で高々2", "共通ラベルのある A で高々3"),
], strict=True):
    assert all(u in e for u in en) and all(u in j for u in jp)
assert "degree at least two" in tex and "次数2以上の分割因子が7個以上" in ja
assert "392 choices for the 14 candidates" in tex and "392選択すべて" in ja
assert "2,016 choices" in readme and "1,189 real allocations" in readme
assert "715 multisets" in readme
assert "Both rows in (51)" in log("nodes168")
assert "[(1, 8), (2, 8), (3, 2)]" in log("lifts168")
assert "705 multisets give 36 and 10 give 37" in log("system168")
assert "All 2016 choices match" in log("counts")
assert "(2, 14, 14), (4, 177, 142), (6, 1189, 900)" in log("counts")
assert "14 minimum profiles" in log("counts")
print("Five theorem statements, (51) signs, (60) populations and low multiplicities verified.")
assert "659 by 515, rank 515 modulo 10007" in log("weighted168")
assert "721 samples, degrees 720 and 720, gcd degree 484" in log("nodes168")
assert "(266, 103, 44)" in log("riccati168")
for expression in (r"n\ge26",r"d\le52"):
    assert tex.count(expression)==ja.count(expression)==2
assert "quadratic discriminants must have the same class" in tex
assert "判別式は $K^\\times/(K^\\times)^2$ で同じ類" in ja
with (root/"results/lifts168.tsv").open(encoding="ascii",newline="") as f:
    planes=list(csv.DictReader(f,delimiter="\t"))
assert len(planes)==18 and sum(int(p["through_a"]) for p in planes)==16
assert {(p["profile"],p["observed"]) for p in planes}=={
    k for k,v in now.items() if v["new_bound"]=="2"}
print("2016 rows in each choice table, 392 minimum choices, 18 height rows and numerical tables verified.")
assert sha256((root / "results/choices167.tsv").read_bytes()).hexdigest()=="c5a04abab827cfccdfae99ba4c26f35fbd22eda2cae8a42962a940c4ed58abdc"
assert sha256((root / "results/choices165.tsv").read_bytes()).hexdigest()=="5066bd14c61358c417b1853db62329f1b16b4069477c3ede48f057d2f7334404"
assert sha256((root / "results/choices166.tsv").read_bytes()).hexdigest()=="546f806fb280d2ae12b2a8150c81e93e1ae5193a27b60406e403696890603930"
for n, h in [
    (
        "allocations152",
        "7e8b1a3e25d50be17c08e79bd913d04e298fca09031f3f1efe3e030de1e33867",
    ),
    ("frames161", "236b9fb7727b95bc5c648f851616e5e4e46f040f8b826d2aa922fd37fffcf103"),
    ("minimum153", "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee"),
    ("minimum158", "5442d987fb14e7b38cbbb27617cbdf457fa029e711719cefd29d7a135ef41023"),
    ("minimum159", "65072660161e351dc5ba08d379de0eeae26df64fae7c3c3dca13bbbe7f93f40e"),
    ("minimum160", "3e264e5f6c3319e7cef9d140e95cb3349c5daa67659bcdfa032bac2512dab889"),
    ("minimum161", "cd3df3bedfc22a230cda85ffaffb3ab1b13d93bda0e8ed4ee7bee546b55942ef"),
    ("minimum162", "037e57b45f8513dffeb2695271973bbbb26241cf1bca73d37a0a037d3b7b1756"),
    ("minimum163", "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e"),
    ("pencils152", "38033fbb62b0b2e0d419efdc98e798f1916a9999b42b03862c3305f51f72e7d7"),
    ("trace161", "73ac237988e1f7a4be18dd5ef7158e608253280791b29d2ed18d49e58e58ce0a"),
]:
    assert sha256((root / "data" / (n + ".txt")).read_bytes()).hexdigest() == h
print("60 matching displays, 682 Japanese lines, metadata, 3 references and 11 data files verified.")


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 29
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25687352"
        assert [e[2] for e in pdf.get_toc()] == [2, 8, 11, 16, 20, 29]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25687292",
            "https://doi.org/10.5281/zenodo.25687252",
            "https://doi.org/10.5281/zenodo.25687352",
            "https://doi.org/10.5281/zenodo.25687317",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.168" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 28
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "000001222222122" in pages[19] and "000002221221222" in pages[19]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 307
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        for k,i in enumerate((2,8,11,16,20),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "9614964440352" in dense[-1] and "1998" in dense[-1]
        assert dense[-1].count("atleastsevenheavy")==3
        assert "392choicesforthe14candidates" in dense[-1]
        assert "659×515" in dense[14] and "d≤52" in dense[14]
        assert "10712311691191382774426610344" in dense[12]
        assert "discriminantproduct342" in dense[21]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 61))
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
pdf_name = "GST_v3.168_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "29 pages, 6 sections, 60 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "696b25bc13eb3cfa3ad1d5c6b8ac03e179acc2517563a60755f1e2c86cb51bc7"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
