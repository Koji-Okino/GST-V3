"""Exercise the actual profile entry point and verify its answers from labels."""
import contextlib
import csv
import io
import json
from pathlib import Path
import sys
from unittest.mock import patch

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
import profiles

def rows(path):
    with (root / path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))

def call(args, *, invalid=False):
    out, err = io.StringIO(), io.StringIO()
    with patch.object(sys, "argv", ["profiles.py", *map(str, args)]), \
            contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            profiles.main()
        except SystemExit as exc:
            assert invalid and exc.code == 2 and "error:" in err.getvalue()
            return
    assert not invalid and not err.getvalue()
    return json.loads(out.getvalue())

def main():
    cells = [tuple(map(int, r["state_ids"].split())) for r in rows("examples/cells.csv")]
    cat = rows("previous/upstream/catalogue.csv")
    assert len(cells) == 140 and len(cat) == 204
    # Compare the actual low-bit residues without using the stored violation sets.
    good = []
    for r in profiles.ROWS:
        a = r["labels"]
        solved = set()
        for i, cell in enumerate(cells):
            mask = (1 << (len(cell)-1).bit_length()) - 1
            if len({a[j] & mask for j in cell}) == len(cell):
                solved.add(i)
        good.append(solved)
    counts = []
    for six, field in enumerate(("arbitrary_length_ids", "six_bit_ids")):
        flag = ["--six"] if six else []
        cases = [[0], [2288053247], [580748061], [0, "--cost", 216-six],
                 [49151, "--cost", 216-six]]
        expected = []
        for spec in cases:
            o = call([*spec, *flag, "--labels"])
            ids = o["record_ids"]
            assert len(set(ids)) == len(ids) == 66-six and (20 in ids) == (not six)
            assert o["records"] == [profiles.ROWS[j] for j in ids]
            assert o["class_size"] == (49152 if "--cost" in spec else 2288053248)
            assert sum(140-len(good[j]) for j in ids) == o["total_violations"]
            if "--cost" in spec:
                assert o["total_violations"] == 216-six
            assert profiles.rank(sorted(ids + [20]*six), 216 if "--cost" in spec else None) == spec[0]
            expected.append(ids)
        n = 0
        for i, r in enumerate(cat):
            query = list(map(int, r[field].split()))
            assert len(query) == 38-six and int(r["id"]) == i
            bad = call([*cases[i % len(cases)], *flag, "--query", *query])
            assert bad["answer"] == {"incompatible": True, "catalogue_id": i}
            for h in range(len(query)):
                q = query[:h] + query[h+1:]
                k = n % len(cases)
                result = call([*cases[k], *flag, "--query", *q])
                ans = result["answer"]
                j = ans["record_id"]
                assert result["record_ids"] == expected[k] and j in expected[k]
                assert ans == dict(profiles.ROWS[j], record_id=j)
                assert set(q) <= good[j]
                n += 1
        assert n == 204*(38-six)
        counts.append(n)
        print("PASS", field, "204 obstruction IDs and", n, "one-cell deletion occurrences")
    invalid = [[-1], [2288053248], [49152, "--six", "--cost", 215],
               [0, "--query", 0, 0], [0, "--query", -1], [0, "--query", 140],
               [0, "--query", *range(39)], [0, "--six", "--query", *range(38)]]
    for args in invalid:
        call(args, invalid=True)
    print("PASS 10 indexed label outputs, 408 obstruction IDs,", sum(counts),
          "deletion answers and", len(invalid), "invalid inputs")

if __name__ == "__main__":
    main()
