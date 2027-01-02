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

for term in (r"NA^3", r"aw u_w", r"X_i T_j b-X_j T_i b"):
    assert term in tex and term in ja
    reject(equations, tex.replace(term,"0"), ja)
    reject(equations, tex, ja.replace(term,"0"))
    reject(equations, tex.replace(term,"0"), ja.replace(term,"0"))
print("Detected three supplemental formula changes in each language and both together")

metadata = common["metadata"]
readme, meta = read("README.md"), read("ZENODO.md")
_, refs, _ = metadata(tex, ja, readme, meta)
targets = ["Version: v3.210", "2027-01-02", "Preprint", common["DOI"],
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
print("Detected changes in seven study summaries")

command = common["COMMAND"]
printed = common["printed_command"]
printed(command)
errors = ["-", "", "\u2013", "\u2014", "\u2212", "- -", "\u2010\u2010"]
for bad in errors:
    reject(printed, command.replace("--", bad))
print("Detected command dash changes", len(errors))

coverage = common["coverage"]
coverage(read)
for name, i, j in [("small210", 0, 16), ("small210", 2, 12),
                   ("small210", 3, 11), ("other210", 2, 5),
                   ("direct210", 1, 10), ("plane210", 2, 5), ("plane210", 26, 6),
                   ("binomial210", 3, 5)]:
    key = "results/" + name + ".log"
    lines = read(key).splitlines()
    fields = lines[i].split()
    fields[j] = str(int(fields[j]) + 1)
    lines[i] = " ".join(fields)
    reject(coverage, lambda n: "\n".join(lines) if n == key else read(n))
print("Detected eight altered numerical fields independently of digests")
table = common["table"]
table(tex, ja, read)
for i in range(9):
    row = read("results/small210.log").splitlines()[4*i].split()[12:]
    key = "&".join(row[:8] + row[-2:])
    assert key in tex and key in ja
    reject(table, tex.replace(key, key+"0"), ja.replace(key, key+"0"), read)
print("Detected synchronized edits in all nine triples")
