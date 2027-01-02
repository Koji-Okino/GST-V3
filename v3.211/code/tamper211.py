"""Negative controls on in-memory copies. No release files are changed."""
from pathlib import Path
from runpy import run_path

common = run_path(str(Path(__file__).resolve().with_name("documents.py")))
files = common["snapshot"]()


def read(name):
    return files[name].decode("utf8")


def reject(test, *args):
    try:
        test(*args)
    except AssertionError:
        return
    raise AssertionError("Missed mutation in " + test.__name__)


def edits(doc, pattern):
    for match in pattern.finditer(doc):
        i = match.start(1)
        yield doc[:i] + "1+" + doc[i:]


inventory = common["inventory"]

inventory(files)
for name, data in files.items():
    reject(inventory, {**files, name: data + b"!"})
    reject(inventory, {k: b for k,b in files.items() if k != name})
reject(inventory, {**files, "unlisted.txt": b"x"})
print("Detected file changes, deletions and additions", len(files), len(files), 1)

tex, ja = read("paper.tex"), read("PROOF_ja.md")
equations = common["equations"]
equations(tex, ja)
total = 0
for a,b in zip(edits(tex, common["EN"]), edits(ja, common["JA"]), strict=True):
    reject(equations, a, ja)
    reject(equations, tex, b)
    reject(equations, a, b)
    total += 1
assert total == common["EQUATIONS"]
print("Detected English, Japanese and synchronized display edits",total,total,total)

metadata = common["metadata"]
readme, meta = read("README.md"), read("ZENODO.md")
_, refs, _ = metadata(tex, ja, readme, meta)
targets = ["Version: v3.211", "2027-01-02", "Preprint", common["DOI"],
           "Okino, Koji", "SD Lab LLC", common["ORCID"], common["TITLE"],
           common["REPO"]] + refs
for text in targets:
    assert text in meta
    reject(metadata, tex, ja, readme, meta.replace(text, text+"!", 1))
print("Detected metadata changes", len(targets))

transcripts = common["transcripts"]
transcripts(read)
for name in common["STUDIES"]:
    key = "results/" + name + ".log"
    changed = read(key).rstrip() + "!\n"
    reject(transcripts, lambda n: changed if n == key else read(n))
print("Detected changes in five study summaries")

command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))

coverage = common["coverage"]
coverage(tex,ja,read)
for name,term in (("bounds211","5884"),("grid211","426"),("nodes211","61539"),
                  ("direct211","7912"),("minors211","checks 12")):
    path="results/"+name+".log"
    assert term in read(path)
    changed=read(path).replace(term,"0")
    reject(coverage,tex,ja,lambda n: changed if n==path else read(n))
print("Detected five altered numerical summaries")
for old in ("64708&49999","121&1","UUUU,","0123456&"):
    assert old in tex and old in ja
    reject(coverage,tex.replace(old,"XXX"),ja.replace(old,"XXX"),read)
print("Detected four synchronized table and word changes")

for name,term in (("nodes211","126 151"),("grid211","67 9 357")):
    path = "results/"+name+".log"
    assert term in read(path)
    reject(coverage,tex,ja,lambda n: read(n).replace(term,"0") if n==path else read(n))
for term in ("=624",r"b[(b-1)\epsilon_2+\epsilon_3]"):
    assert term in tex and term in ja
    reject(coverage,tex.replace(term,"0"),ja.replace(term,"0"),read)
print("Detected two additional log changes and two synchronized proof changes")
