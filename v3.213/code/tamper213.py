"""Exercise negative controls using in-memory copies only."""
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
    reject(inventory, {**files, name: data+b"!"})
    reject(inventory, {k: b for k, b in files.items() if k != name})
reject(inventory, {**files, "unlisted.txt": b"x"})
print("Detected file changes, deletions and additions", len(files), len(files), 1)

tex, ja = read("paper.tex"), read("PROOF_ja.md")
equations = common["equations"]
equations(tex, ja)
total = 0
for a, b in zip(edits(tex, common["EN"]), edits(ja, common["JA"]), strict=True):
    reject(equations, a, ja)
    reject(equations, tex, b)
    reject(equations, a, b)
    total += 1
assert total == common["EQUATIONS"]
print("Detected English, Japanese and synchronized display edits", total, total, total)

metadata = common["metadata"]
readme, meta = read("README.md"), read("ZENODO.md")
keys, refs, _ = metadata(tex, ja, readme, meta)
targets = ["Version: v3.213", "2027-01-02", "Preprint", common["DOI"], "Okino, Koji",
           "SD Lab LLC", common["ORCID"], common["TITLE"], common["REPO"], keys] + refs
for text in targets:
    assert text in meta
    reject(metadata, tex, ja, readme, meta.replace(text, text+"!", 1))
print("Detected metadata changes", len(targets))

transcripts = common["transcripts"]
transcripts(read)
for name in common["STUDIES"]:
    key = "results/"+name+".log"
    changed = read(key).rstrip()+"!\n"
    reject(transcripts, lambda n: changed if n == key else read(n))
print("Detected changes in seven study transcripts")

command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))

# Work on examples directly, independently of the file hashes.
examples = common["worked_examples"]
examples(tex, ja, read)
for token in ("-13,-6,-2,11", "-57,-39,-30,3", "5 & 284", "6 & 391",
              "7 & 518", "8 & 689", "$3x^{4p+11}$"):
    assert tex.count(token) == ja.count(token) == 1
    a, b = tex.replace(token, token[:-1]+"0"+token[-1]), ja.replace(token, token[:-1]+"0"+token[-1])
    reject(examples, a, ja, read)
    reject(examples, tex, b, read)
    reject(examples, a, b, read)
print("Detected changes to worked examples in English, Japanese and both", 7, 7, 7)
