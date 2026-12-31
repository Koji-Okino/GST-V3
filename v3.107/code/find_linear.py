"""Optional search for linear.json. The independent pass in linear.py checks every integer."""
import limit
import json,sys,math
from fractions import Fraction
from linear import inputs30, system30, verify
import numpy as np
from scipy.optimize import linprog

def integer(z):
    q=[Fraction(float(t)).limit_denominator(100000) for t in z]
    m=math.lcm(*(f.denominator for f in q))
    return [int(m*f) for f in q]

def solve(ep,w,full):
    labels,roots,vectors,names,rules,eq = system30(ep,w,full)
    n = len(names)
    k = len(vectors)
    Q = np.array(list(eq.values()))
    R = np.array(list(rules.values()))
    A = np.c_[R[:,:n],np.zeros((len(R),k))]
    b = R[:,n]
    opt = linprog(np.ones(n+k),A_ub=-A,b_ub=-b,
                  A_eq=Q,b_eq=np.zeros(len(Q)),bounds=[(None,None)]*n+[(0,None)]*k)
    if opt.success:
        arr=integer(opt.x)
        return dict(height=dict(zip(names,arr[:n],strict=True)),rays=arr[n:])
    assert opt.status==2
    # Nonnegative weights for inequalities, signed weights for equalities.
    dual=linprog(np.r_[np.ones(len(R)),np.zeros(len(Q))],
                 A_eq=np.r_[np.c_[R[:,:n].T,Q[:,:n].T],[np.r_[b,np.zeros(len(Q))]]],
                 b_eq=np.r_[np.zeros(n),1],
                 A_ub=np.c_[np.zeros((k,len(R))),Q[:,n:].T],b_ub=np.zeros(k),
                 bounds=[(0,None)]*len(R)+[(None,None)]*len(Q))
    assert dual.success
    arr=integer(dual.x)
    return dict(inequality={x:i for x,i in zip(rules,arr[:len(R)],strict=True) if i},
                equality={x:i for x,i in zip(eq,arr[len(R):],strict=True) if i})

if __name__=='__main__':
    all30={}
    for ep,w,f in inputs30():
        all30[w]=solve(ep,w,f)
        verify(ep,w,f,all30[w])
    print(json.dumps(all30,sort_keys=True,indent=1))
