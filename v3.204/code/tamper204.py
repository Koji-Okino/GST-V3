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
for text in ["Version: v3.204", "2027-01-01", "Preprint", common["DOI"],
             "Okino, Koji", "SD Lab LLC", common["ORCID"], common["TITLE"],
             common["REPO"], "10.5281/zenodo.25820714", "10.5281/zenodo.25816289","10.5281/zenodo.25757894"]:
    assert text in meta
    reject(metadata, tex, ja, readme, meta.replace(text, text+"!", 1))
print("Detected 12 metadata changes")

transcripts = common["transcripts"]
transcripts(read)
for name in common["STUDIES"]:
    key = "results/" + name + ".log"
    changed = read(key).rstrip() + "!\n"
    reject(transcripts, lambda n: changed if n == key else read(n))
print("Detected changes in thirteen study summaries")

# Directly test the same predicate used on the extracted PDF page.
command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))
