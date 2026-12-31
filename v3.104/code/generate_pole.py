"""Search for a certificate. Only the integer verifier is needed to use it."""
import limit
from fractions import Fraction as Fr
from math import lcm
from pathlib import Path
from scipy.optimize import linprog
import numpy as np
import json
import pole_certificate as pc


def generate():
    base=np.array(pc.weak,dtype=float)
    rows=[np.array(s,dtype=float) for s in pc.splits]
    target=np.array(pc.target,dtype=float)
    records=[]
    contexts=[]
    def append(rec,used):
        contexts.append(frozenset(used))
        records.append(rec)
        return len(records)-1
    def solve(path):
        for t,l in enumerate(contexts):
            if l.issubset(path): return t
        a=np.vstack([base]+[rows[r][j] for r,j in path])
        out=linprog(-target,A_ub=a,b_ub=np.zeros(len(a)),bounds=(-1,1),method='highs-ds')
        assert out.success
        if out.fun > -1e-7:
            coeff=[Fr(float(-y)).limit_denominator(1000000) for y in out.ineqlin.marginals]
            den=lcm(*(f.denominator for f in coeff))
            coeff=[int(f*den) for f in coeff]
            head=[]; tail=[]; used=[]
            for idx,c in enumerate(coeff[:len(base)]):
                if c: head.extend([idx,c])
            for (r,j),c in zip(path,coeff[len(base):]):
                if c: tail.extend([r,j,c]); used.append((r,j))
            return append([0,den,len(head)//2,*head,*tail],used)
        scores=[np.min(s@out.x)/len(s)**1.5 for s in rows]
        r=int(np.argmax(scores))
        if scores[r]<1e-7: raise ValueError(out.x)
        used=set()
        children=[]
        for j in range(len(rows[r])):
            ch=solve(path+[(r,j)])
            if (r,j) not in contexts[ch]: return ch
            used.update(contexts[ch]-{(r,j)})
            children.append(ch)
        return append([1,r,*children],used)
    root=solve([])
    seen={}
    result=[]
    def trim(idx):
        if idx in seen: return seen[idx]
        rec=records[idx]
        if rec[0]: rec=[1,rec[1]]+[trim(k) for k in rec[2:]]
        seen[idx]=len(result)
        result.append(rec)
        return seen[idx]
    trim(root)
    return result

if __name__=='__main__':
    p=Path('pole_certificate.json')
    data=generate()
    p.write_text('[\n'+',\n'.join(json.dumps(r,separators=(',',':')) for r in data)+'\n]\n',encoding='utf-8')
    pc.verify(p)
