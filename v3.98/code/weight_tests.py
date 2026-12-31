"""Increment each integer weight or reverse one strict comparison at a time."""
import limit
import json
from pathlib import Path
import sys

import residual
import second


def test(rows,records):
    covered, first = residual.verify(rows,records)
    other, stats = second.verify(rows,records)
    assert covered == other and first == [s[:-1] for s in stats]
    def rejected(record,item):
        for module in (residual, second):
            try:
                module.verify(rows,[a for a in records if a[0]==record[0]])
            except (AssertionError, ValueError):
                pass
            else:
                raise AssertionError((module.__name__,record[0],item))

    total = 0
    for record in records:
        E,T = record[5:7]
        C = record[7]
        for item in E+T+[record[8]]:
            original = item[-1]
            item[-1] += 1
            rejected(record,item)
            item[-1] = original
            total += 1
        for item in C:
            item[0],item[1] = item[1],item[0]
            rejected(record,item)
            item[0],item[1] = item[1],item[0]
            total += 1
        print('Row',record[0],'bound',record[8][4],'-',len(E),'equations,',len(T),'inequalities, one hypothesis,',len(C),'comparisons.')
    assert residual.verify(rows,records) == (covered,first)
    assert second.verify(rows,records) == (other,stats)
    print('Both verifiers rejected all',total,'changes and accepted the unaltered records.')


if __name__ == '__main__':
    data = Path(__file__).resolve().parents[1]/'data'
    if len(sys.argv) not in (1,3):
        raise SystemExit('Usage: python3 -B code/weight_tests.py [INPUT CERTIFICATES]')
    source, cert = map(Path,sys.argv[1:]) if len(sys.argv)==3 else (data/'survivors.txt',data/'residual.jsonl')
    rows = [line.split() for line in source.read_text(encoding='ascii').splitlines()]
    records = list(map(json.loads,cert.read_text(encoding='ascii').splitlines()))
    test(rows,records)
