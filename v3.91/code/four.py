"""Check the three visible splits on 1235, without any interval enumeration."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

letters = dict(zip("ABCDEFGHIJKLMNO",
                   list("12345") + ["".join(e) for e in combinations("12345", 2)]))
profile = "111101112112222"
degrees = {x: int(v) for x, v in zip(letters, profile)}
residual = {"F": "35", "G": "13", "J": "23"}

def choose(w):
    assert Counter(w.upper()) == Counter("ABCDFGHJK")
    result = ""
    for x, (i, j) in residual.items():
        k = w.upper().index(x)+1
        turn = w[k:] + w[:k].swapcase()
        assert 9-sum(degrees[y] for y,t in letters.items() if (i in t)==(j in t)) == 1
        values = []
        sign = 1
        for c in turn:
            y = c.upper()
            step = int(i in letters[y]) - int(j in letters[y])
            if not step:
                sign = -sign
            elif y in residual:
                values.append(sign*step*(1 if c.isupper() else -1))
        assert len(values)==2
        if values[0]!=values[1]:
            result += x
    return result

if __name__=="__main__":
    src = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"data"/"survivors.txt"
    calls = Counter(choose(w) for p,w in map(str.split,src.read_text().splitlines()) if p==profile)
    assert calls=={"FG":12, "FJ":12, "GJ":32}
    print("1235", sorted(calls.items()), "total", sum(calls.values()))
