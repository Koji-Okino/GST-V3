"""A second kernel calculation and a score check from the sparse output.

The kernel check uses the same contact system but writes (18) from the
explicit projections in (8) and uses the SymPy nullspace routine.
The last score check expands all coefficients on the recorded contacts.
"""
import limit
import csv, json, math, hashlib
from collections import Counter
from pathlib import Path
from sympy import Matrix
from contacts import system, planes, res
from local import E, der_rows, pr
from words import reflect

BASE=Path(__file__).resolve().parents[1]

def load(file):
    return json.loads((BASE/'data'/file).read_text('ascii'))

def read(file):
    with (BASE/'results'/file).open(encoding='ascii',newline='') as fp:
        return list(csv.DictReader(fp,delimiter='\t'))

def counts():
    # Equation (11) uses the first eligible row at each mark as reference.
    stages=read("stages.tsv")
    assert len(stages)==30 and {r["word"] for r in stages}==set(load("certificates.json"))
    for r in stages:
        s=system(r["word"])
        nrows=13+sum(sum(c[0] not in p for p in planes)-1 for c in s["marks"])
        rows=s["eq"]
        assert all(any(row) for row in rows)
        assert len(rows)==int(r["equations"])<=nrows and s["n"]==int(r["coordinates"])
        if r["word"]=="001222222":
            assert (nrows,len(rows),len(set(rows)),Matrix(rows).rank())==(44,35,30,21)
    print("30 equation counts checked. For 001222222: 44 attempted, 35 nonzero, 30 distinct, rank 21.")


def kernels():
    explicit=[(0,0,0,1),(0,0,1,0),(0,0,1,-1),(0,-1,1,0),(-1,0,0,1),
              (0,-1,1,1),(0,-1,1,-1),(-1,0,1,1),(-1,0,-1,1),
              (1,-1,0,-1),(1,-1,1,0)]
    def ev(row,x):
        return sum(v*w for v,w in zip(row,E[x],strict=True))
    scale={}
    for row,p in zip(explicit,planes,strict=True):
        assert ''.join(x for x in E if not ev(row,x))==p
        index=next(i for i,t in enumerate(row) if t)
        m=row[index]*pr[p][index]
        assert m and tuple(m*t for t in row)==pr[p]
        scale[p]=m
    words=set(load("certificates.json"))|{"111212221"}
    marks=terms=0
    for w in sorted(words):
        s=system(w)
        for c in s["marks"]:
            X=c[0]
            names=[y for d,y in s["key"] if d==c]+[p for p in planes if X in p]
            def equation(row,p,r):
                m=ev(row,X)
                v=[0]*len(names)
                if m:
                    for y in p+r:
                        if y in s["labels"]:
                            v[names.index(y)]=-m
                    return list(row)+v
                v[names.index(p)]=-1
                return [scale[p]*t for t in row]+v
            eq=Matrix([equation(*a) for a in zip(explicit,planes,res,strict=True)])
            N=Matrix.hstack(*eq.nullspace())[4:,:]
            labels,vectors=der_rows(s,c)
            assert [a for a,b,d in labels]==names
            for j,v in enumerate(vectors):
                D=math.lcm(*(int(t.q) for t in N.row(j)))
                assert tuple(int(t*D) for t in N.row(j))==v
            marks+=1
            terms+=len(labels)
    print("Kernel audit from 11 explicit projections:",len(words),"words,",marks,"marks,",terms,"functionals.")

def score():
    doc=load("cert123.json")
    assert doc["H"]==[["B",1544]] and [k for k,a in doc['R']]==["AI","AN","AW","BI","BO","BW","FI","FL","FO","IW"]
    s=system("111212221")
    coeff=Counter()
    for c,y,z in doc['Z']:
        coeff[c,y]+=z
    ht=Counter(B=1544)
    for x,y in [(y,t) for c,y,t in doc['Z']]:
        ht[x]-=y
    degrees=dict(zip("ABFHIJLNOW",[1,1,2,2,1,2,2,2,1,1]))
    for (x,y),z in doc['R']:
        ht[x]+=degrees[y]*z
        ht[y]+=degrees[x]*z
    for y,z in ht.items():
        coeff[next(k for k in s['key'] if k[1]==y)]+=z
    out=Counter()
    columns=[]
    for i,row in enumerate(read("final549.tsv")):
        v=Counter()
        for tok in row["positive_coordinates"].split():
            k,t=tok.split('=')
            c,y=k.split('.')
            assert (c,y) in s['key'] and int(t)>0 and not v[c,y]
            v[c,y]=int(t)
        assert int(row['index'])==i and len({c for c,y in v})==1
        columns.append([v[k] for k in s['key']])
        loc=next(iter(v))[0]
        assert all(sum(v[k]*a for k,a in zip(s['key'],r,strict=True))==0 for r in s['eq'])
        b=sum(v[k]*a for k,a in coeff.items())
        for (x,y),a in doc['R']:
            b-=a*min(v[loc,x],v[loc,y]*(1+(x=='F')))
        assert b==int(row['score']) and b<=0
        out[b==0]+=1
    assert out=={False:502,True:47}
    assert columns==sorted(columns) and len(set(map(tuple,columns)))==549
    raw=json.dumps(columns,separators=(',',':')).encode('ascii')
    line='SHA-256 sorted columns '+hashlib.sha256(raw).hexdigest()
    assert line in (BASE/'results/fan_check.log').read_text('ascii').splitlines()
    print("Expanded coefficient check: 549 columns, 502 negative, 47 zero.")

def lists():
    d=load("certificates.json")
    selected={w for w in d if sum(map(int,w))==13}
    excluded=selected|{reflect(w) for w in selected}
    last={r['motion_ABFHIJLNO'] for r in read("before_last.tsv")}
    assert len(selected)==25 and len(excluded)==49
    assert last=={"111212221",reflect("111212221")} and not (last&excluded)
    assert sum(1 for r in read("columns.tsv")if r['word'] in selected)==1348
    initial={r["motion_ABFHIJLNO"] for r in read("initial14.tsv")}
    remain={r["motion_ABFHIJLNO"] for r in read("remaining14.tsv")}
    assert len(initial)==26 and len(remain)==17
    stationary={"112222222"[:j]+"0"+"112222222"[j+1:] for j in range(2,9)}
    assert stationary<=initial-remain
    print("Last pair separated from the earlier 49. All seven stationary-quadratic words excluded.")

if __name__=="__main__":
    counts()
    kernels()
    score()
    lists()
