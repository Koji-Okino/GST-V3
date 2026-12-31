"""Controls and in-memory mutation tests for both determinant verifiers."""
import limit
from copy import deepcopy
import json
from pathlib import Path
import logs
import logsecond


def main():
    base = Path(__file__).resolve().parents[1]/'data'
    rows = [s.split() for s in (base/'survivors.txt').read_text(encoding='ascii').splitlines()]
    records = [json.loads(s) for s in (base/'logs.jsonl').read_text(encoding='ascii').splitlines()]
    original = {r[0]:r for r in records}
    baseline = logs.verify(rows,records)
    assert baseline == logsecond.verify(rows,records)
    both = (logs,logsecond)
    count = 0

    def mutate(i,label,change):
        nonlocal count
        record = deepcopy(original[i])
        change(record)
        for module in both:
            try:
                module.verify(rows,[record])
            except (ValueError,AssertionError):
                pass
            else:
                raise AssertionError((module.__name__,label))
        count += 1
        print('%02d rejected' % count,label)

    def derivative(record):
        return next(t for t in record[6] if t[0]=='der')

    def reverse(record):
        # Reverse the tuple and exchange the two side products. All
        # determinant powers are unchanged, but the order is wrong.
        i,j,k,l,u,v,c = record[6][0]
        record[6][0] = [i,l,k,j,v,u,c]

    # Two harmless changes. Negate a relation, and rotate the first
    # four-point term by one place, exchanging the two side products.
    good = deepcopy(original[19])
    d = derivative(good)
    d[3] = [-a for a in d[3]]
    i,j,k,l,u,v,c = good[6][0]
    good[6][0] = [j,k,l,i,v,u,c]
    assert logs.verify(rows,[good]) == logsecond.verify(rows,[good])
    print('Original records, reversed relation signs and rotated tuple accepted.')

    mutate(50,'incomplete orbit',lambda r:r[3].pop())
    mutate(50,'zero contrast',lambda r:r[4].append([0]*5))
    mutate(50,'invalid equation index',lambda r:r[5][0].__setitem__(0,-1))
    mutate(50,'altered equation multiplier',lambda r:r[5][0].__setitem__(1,1))
    mutate(50,'zero term multiplier',lambda r:r[6][0].__setitem__(-1,0))
    mutate(50,'altered term multiplier',lambda r:r[6][0].__setitem__(-1,1))
    mutate(50,'repeated point',lambda r:r[6][0].__setitem__(0,r[6][0][1]))
    mutate(50,'wrong orientation with unchanged exponents',reverse)
    mutate(50,'empty combination',lambda r:r.__setitem__(slice(5,7),[[],[]]))
    mutate(44,'missing second case',lambda r:r[6].pop())

    # Copy the entire balanced first certificate into the second case.
    # Its use of 0 and 14 together fails when the points can coincide.
    def wrong_branch(r):
        r[5][1],r[6][1] = r[5][0],r[6][0]

    mutate(44,'forbidden endpoint coincidence',wrong_branch)
    mutate(44,'wrong contrast for comparison',lambda r:r[4].__setitem__(5,[-x for x in r[4][5]]))
    mutate(19,'unrecognized derivative mark',lambda r:derivative(r).__setitem__(1,5))
    mutate(19,'nonrelation',lambda r:derivative(r)[3].__setitem__(0,1))
    mutate(19,'repeated derivative index',lambda r:derivative(r)[2].__setitem__(0,3))
    mutate(19,'wrong derivative sign outlier',lambda r:derivative(r).__setitem__(slice(4,6),[0,1]))
    mutate(19,'duplicate derivative opponent',lambda r:derivative(r).__setitem__(6,0))
    mutate(19,'zero derivative multiplier',lambda r:derivative(r).__setitem__(7,0))
    mutate(19,'missing derivative inequality',lambda r:r[6].remove(derivative(r)))

    assert count==19
    assert all(m.verify(rows,records)==baseline for m in both)
    print('Both verifiers rejected all 19 changes. Unaltered controls passed again.')


if __name__=='__main__':
    main()
