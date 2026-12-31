"""Optional witness search. Run transfer.py afterwards on any new candidate file."""
import limit
import json, math
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from transfer import prior, rows

def integer(x):
    q=[Fraction(float(t)).limit_denominator(100000) for t in x]
    scale=math.lcm(*(t.denominator for t in q))
    return [int(t*scale) for t in q]

def search():
    cert={}
    for e,w,f in prior():
        names,rules=rows(e,w,f)
        M=np.array(list(rules.values()))
        A,b=M[:,:-1],M[:,-1]
        ans=linprog(np.ones(len(names)),A_ub=-A,b_ub=-b,bounds=(None,None))
        if ans.success:
            z=integer(ans.x)
            assert min(z)>=0 and all(sum(x*y for x,y in zip(a,z))>=a[-1] for a in rules.values())
            cert[w]=dict(zip(names,z,strict=True))
        else:
            dual=linprog(np.ones(len(b)),A_eq=M.T,b_eq=[0]*len(names)+[1],method='highs-ds')
            assert dual.success
            z=integer(dual.x)
            assert min(z)>=0
            cert[w]={j:t for j,t in zip(rules,z,strict=True) if t}
            v=[sum(t*rules[j][i] for j,t in cert[w].items()) for i in range(len(names)+1)]
            assert not any(v[:-1]) and v[-1]>0
    print(json.dumps(cert,sort_keys=True,indent=1))
if __name__=='__main__':search()
