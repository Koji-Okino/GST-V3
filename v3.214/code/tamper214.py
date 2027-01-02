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
targets = ["Version: v3.214", "2027-01-02", "Preprint", common["DOI"], "Okino, Koji",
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
print("Detected changes in eight study transcripts")

command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))

height_test = common["height_test"]
height_test(tex, ja)
cases = [
    (r"Q_p(M) & Q_p(M)\ne0", r"Q_p(M) & Q_p(M)=0"),
    (r"\operatorname{lc}_c E_{M,p} & Q_p(M)=0", r"0 & Q_p(M)=0"),
    (r"H\nmid \widehat Q_p(M)", r"H\mid \widehat Q_p(M)"),
    (r"Q_p(2p)=0", r"Q_p(2p)=1"),
    (r"H>|\widehat Q_p(M)|>0", r"H>|\widehat Q_p(M)|<0"),
]
for old, new in cases:
    assert old in tex and old in ja
    a, b = tex.replace(old, new), ja.replace(old, new)
    reject(height_test, a, ja)
    reject(height_test, tex, b)
    reject(height_test, a, b)
print("Detected English, Japanese and synchronized height test edits", *(3*[len(cases)]))
