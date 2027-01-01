"""Return a concrete record or the ID of a smallest obstruction."""
from model import records, F
from functools import cache
import argparse, json

@cache
def bank():
    return records()


def classify(ids,mode):
    if mode not in ("six","any"):
        raise ValueError("Use six or any")
    if len(ids) > (37 if mode == "six" else 38):
        raise ValueError("Outside this cover's size bound")
    if not all(type(i) is int and 0 <= i < 140 for i in ids) or len(set(ids)) != len(ids):
        raise ValueError("Supply distinct cell IDs in 0..139")
    q = set(ids)
    for i,(labels,bits,v) in enumerate(bank()):
        if (mode == "any" or bits == 6) and q.isdisjoint(v):
            return dict(status="compatible",record=i,bits=bits,labels=labels)
    target = q | {139} if mode == "six" else q
    return dict(status="incompatible",catalogue_id=F.index(target))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode",choices=["six","any"])
    ap.add_argument("ids",nargs="*",type=int)
    opts = ap.parse_args()
    try:
        print(json.dumps(classify(opts.ids,opts.mode)))
    except ValueError as e:
        ap.error(str(e))
