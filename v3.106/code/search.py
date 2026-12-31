"""Optional finder. Verification does not use floating point."""
import limit
import json,math
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from heights import system,inputs
def scale(x):
    f=[Fraction(float(t)).limit_denominator(100000) for t in x]
    d=math.lcm(*(t.denominator for t in f))
    return [int(t*d) for t in f]
proof={}
for ep,w,f in inputs:
    names,rules=system(ep,w,f)
    if not rules:continue
    M=np.array(list(rules.values()))
    a,b=M[:,:-1],M[:,-1]
    test=linprog(np.ones(len(names)),A_ub=-a,b_ub=-b,bounds=(None,None))
    if test.success:proof[w]=dict(zip(names,scale(test.x)))
    else:
        sol=linprog(np.ones(len(b)),A_eq=M.T,b_eq=[0]*len(names)+[1],method='highs-ds')
        assert sol.success
        proof[w]={k:t for k,t in zip(rules,scale(sol.x)) if t}
print(json.dumps(proof,sort_keys=True,indent=1))
