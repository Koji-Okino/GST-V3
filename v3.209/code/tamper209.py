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
targets = ["Version: v3.209", "2027-01-02", "Preprint", common["DOI"],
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
print("Detected changes in six study summaries")

command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))

coverage = common["coverage"]
coverage(read)
for name, field in [("ranks209", 3), ("ranks209", 6), ("boundary209", 12),
                    ("gram209", 2), ("grid209", 8)]:
    key = "results/" + name + ".log"
    lines = read(key).splitlines()
    fields = lines[1].split()
    fields[field] = str(int(fields[field]) + 1)
    lines[1] = " ".join(fields)
    reject(coverage, lambda n: "\n".join(lines) if n == key else read(n))
print("Detected five altered study fields independently of digests")

example = common["example"]
example(tex, ja, read)
bad_en, bad_ja = [source.replace("109,65,63,64", "109,75,63,64") for source in (tex,ja)]
reject(example, bad_en, ja, read)
reject(example, tex, bad_ja, read)
reject(example, bad_en, bad_ja, read)
reject(example, tex, ja, read, bad_en)
for key in ["results/grid209.log","results/crossgrid209.log"]:
    changed = read(key).replace("4 9 8 21 110 109 65", "4 9 8 21 110 109 75")
    reject(example, tex, ja, lambda n: changed if n == key else read(n))
print("Detected six example errors across sources, extracted text and both logs")
check = common["crosschecks"]
check(read)
for name, field in [("crossrank209",7),("crossgrid209",9)]:
    target = "results/"+name+".log"
    lines = read(target).splitlines()
    fields = lines[1].split()
    fields[field] = str(int(fields[field])+1)
    lines[1] = " ".join(fields)
    reject(check, lambda n: "\n".join(lines) if n == target else read(n))
print("Detected altered second-prime rank and rational intersection")
