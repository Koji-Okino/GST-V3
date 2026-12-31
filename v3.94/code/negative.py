"""Fault tests on in-memory copies. No archived file is modified."""
from copy import deepcopy
from catalogue import DATA, HASH, RESULTS, arc, compare, inputs, moment, read_records, read_table, second

if not __debug__:
    raise RuntimeError("Enable Python assertions.")


def reject(func, *args):
    try:
        func(*args)
    except (AssertionError, ValueError):
        return
    raise AssertionError("An invalid input was accepted by " + func.__module__ + "." + func.__name__)


def main():
    table, rows = [read_table(name,(DATA/name).read_bytes()) for name in HASH]
    records = {r[0]:r for r in read_records()}
    originals = [records[i] for i in (101,65,336)]
    checks = (moment.verify_all,second.verify_all)
    a, b = [fn(rows,originals) for fn in checks]
    assert a == b and len(a[0]) == 18
    count = 0

    def passed(name):
        nonlocal count
        count += 1
        print("%02d rejected" % count, name)

    def dual(label, modify):
        rec = deepcopy(originals)
        modify(rec)
        for check in checks:
            reject(check,rows,rec)
        passed(label)

    dual("wrong representative", lambda a:a[0].__setitem__(0,102))
    dual("changed profile", lambda a:a[0].__setitem__(1,a[1][1]))
    dual("changed word", lambda a:a[0].__setitem__(2,"AJogBhL"))
    dual("missing reversal", lambda a:a[0][3].pop())
    dual("overlapping certificates", lambda a:a.append(a[0]))
    dual("negative pole index", lambda a:a[0].__setitem__(4,-1))
    dual("pole index past word", lambda a:a[0].__setitem__(4,7))
    dual("pole at a mark of a hidden class", lambda a:a[0].__setitem__(4,2))
    dual("nonzero contrast sum", lambda a:a[0][5][0].__setitem__(0,1))
    dual("zero contrast", lambda a:a[0][5].__setitem__(0,[0]*5))
    dual("missing strict products", lambda a:a[0][6].clear())
    dual("out-of-range product index", lambda a:a[0][6][0].__setitem__(1,1000))
    dual("reversed product indices", lambda a:a[0][6][0].__setitem__(slice(0,2),[5,2]))
    dual("zero product multiplier", lambda a:a[0][6][0].__setitem__(2,0))
    dual("negative product multiplier", lambda a:a[0][6][0].__setitem__(2,-1))
    dual("wrong positive product multiplier", lambda a:a[0][6][0].__setitem__(2,3))
    dual("wrong moment multiplier", lambda a:a[0][7].__setitem__(0,-3))
    dual("truncated moment list", lambda a:a[0][7].pop())
    dual("negative crossing weight at the left endpoint", lambda a:a[1][7].__setitem__(6,-1))
    dual("negative crossing weight at the right endpoint", lambda a:a[2][7].__setitem__(6,-1))
    print("Both certificate verifiers rejected each of the first 20 changes.")

    for name in HASH:
        reject(read_table,name,(DATA/name).read_bytes()[:-1])
        passed("truncation of data/" + name)
    inputs(table,rows)
    bad = table.copy()
    bad[0] = (bad[0][0],"0"*10,bad[0][2])
    reject(inputs,bad,rows)
    passed("wrong residual degrees")
    reject(inputs,table,rows[:-1])
    passed("missing path order")
    reject(arc,"KBFNCG")
    passed("split B,C,F,G between the two arcs")

    for filename in ("candidates.txt","survivors.txt","excluded.tsv","flow.tsv","certcheck.tsv"):
        lines = (RESULTS/filename).read_text(encoding="ascii").splitlines()
        compare(RESULTS,{filename:lines})
        reject(compare,RESULTS,{filename:lines[:-1]})
        passed("missing last row of results/" + filename)
    assert count == 30
    assert all(check(rows,originals) == a for check in checks)
    print("All 30 changes detected. Unmodified controls passed.")


if __name__ == "__main__":
    main()
