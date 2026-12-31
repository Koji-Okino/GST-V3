"""Verify the 18 configurations and build a height plane for each from the labels."""
import limit
from pathlib import Path
from itertools import combinations
from collections import Counter
from csv import DictReader
import sympy as S
from fiber167 import LABELS

results = Path(__file__).resolve().parents[1]/"results"
def points(s,u):
    r,b,c = sorted(set("12345")-set(u))
    i,j = u
    def v(k):
        return int(k in s)
    return (v(r)-v(c),v(b)-v(c),v(i)-v(j),v(i)+v(j)-2*v(c))

def make():
    lines=["profile\tu\ta\tb\tc\tobserved\ttriple_pairs\tplane_count\tmatched\theight_xyz\tthrough_a"]
    count=Counter()
    c_lines=Counter()
    with (results/"choices167.tsv").open(encoding="ascii",newline="") as f:
        for row in DictReader(f,delimiter="\t"):
            if row["new_bound"]!="2":
                continue
            profile=row["profile"]
            w=dict(zip(LABELS,map(int,profile),strict=True))
            u,a,b,c=[row[k] for k in ("unobserved_heavy","light_a","light_b","light_c")]
            obs=row["observed"].split(",")
            assert sorted(s for s in w if w[s]==1)==sorted([a,b,c])
            assert all(w[s]==2 for s in obs) and w[u]==3
            V={s:points(s,u) for s in obs+[a,b,c]}
            def plane(s):
                return V[s][:3]
            assert S.Matrix([plane(a),plane(b)]).rank()==1
            assert S.Matrix([V[a],V[b]]).rank()==2
            assert S.Matrix([V[s] for s in obs]).rank()==4
            assert S.Matrix([plane(s) for s in obs]).rank()==3
            pairs=[s+","+t for s,t in combinations(obs,2) if not S.Matrix([plane(a),plane(s),plane(t)]).det()]
            assert len(pairs)>=2
            # The pullback of such a line has degree six, including
            # two observed fibers of length two. This also bounds D8.
            through_c=[(s,t) for s,t in combinations(obs,2)
                       if not S.Matrix([plane(c),plane(s),plane(t)]).det()]
            assert through_c
            c_lines[len(through_c)]+=1
            options=[]
            for group in combinations(obs,4):
                M=S.Matrix([V[s] for s in group])
                if M.det():
                    continue
                assert M[:,:3].rank()==3
                H=tuple(M[:,:3].gauss_jordan_solve(M[:,3])[0])
                def fits(s):
                    return sum(x*y for x,y in zip(H,plane(s)))==V[s][-1]
                assert tuple(s for s in obs if fits(s))==group
                options.append((not fits(a),group,H))
            skip,group,H=min(options)
            count[len(options),int(not skip)]+=1
            lines.append("\t".join([profile,u,a,b,c,",".join(obs),"|".join(pairs),str(len(options)),
                                    ",".join(group),",".join(map(str,H)),str(int(not skip))]))
    assert len(lines)==19
    assert c_lines=={1:8, 2:8, 3:2}
    print("Lines through c and two observed points (number, choices):", sorted(c_lines.items()))
    print("Matched planes, through a possible, choices:", sorted((k,b,n) for (k,b),n in count.items()))
    return ("\n".join(lines)+"\n").encode("ascii")
if __name__=="__main__":
    out=make()
    assert out==(results/"lifts168.tsv").read_bytes()
    print("All 18 rows and their observed triples verified.")
