"""Negative controls on in-memory copies of the release."""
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
metadata(tex, ja, readme, meta)
for text in ["Version: v3.207", "2027-01-01", "Preprint", common["DOI"],
             "Okino, Koji", "SD Lab LLC", common["ORCID"], common["TITLE"],
             common["REPO"], "10.5281/zenodo.25820738", "10.5281/zenodo.25757894",
             "10.5281/zenodo.25820721", "10.48550/arXiv.math/0201111","10.5281/zenodo.25828103"]:
    assert text in meta
    reject(metadata, tex, ja, readme, meta.replace(text, text+"!", 1))
print("Detected 14 metadata changes")

transcripts = common["transcripts"]
transcripts(read)
for name in common["STUDIES"]:
    key = "results/" + name + ".log"
    changed = read(key).rstrip() + "!\n"
    reject(transcripts, lambda n: changed if n == key else read(n))
print("Detected changes in nine study summaries")

def changed_signs(name):
    s=read(name)
    if name=="results/minors207.log":
        return s.replace("-8257536,-442368","8257536,-442368",1)
    return s

common["supplements"](read)
reject(common["supplements"], changed_signs)
print("Detected a mixed-sign determinant certificate")

# Directly test the same predicate used on the extracted PDF page.
command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))

tables=common['tables']
eq=common['EN'].findall(tex)
tables(eq,read)
for number,old,new in [(20,"57","58"),(40,"35","34"),(41,"50736","50735")]:
    trial=eq.copy()
    trial[number-1]=trial[number-1].replace(old,new,1)
    reject(tables,trial,read)
print("Three table errors detected by transcript comparison.")
