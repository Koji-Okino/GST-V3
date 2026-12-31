"""Exact experiments on interpolation data with freely chosen directions."""
from incidence import *
def sample(forms, nodes, fixed):
    blocks=[]
    for i,(r,m) in enumerate(nodes):
        e=[pol(p).eval(r) for p in forms]
        blocks.append((str(i),(t-r)**m,e,r in fixed))
    return Incidence(forms,blocks)
B=t**5+2
cases=[
 ('balanced',[1,t,t**8,t**9]),
 ('one cusp',[1,t**2,t**8,t**9+t**3]),
 ('two orders',[1,t**3,t**8+t**4,t**9]),
 ('plane projection',[B,B*(t+t**3),B*t**4,t**9])]
cases.extend([('higher contact',[1,t**2,t**8+t**5,t**9]),
              ('even contact',[1,t**2,t**8+t**4,t**9])])
answers=iter([
 (52,34,0,0,0,'-'),(51,33,0,1,0,2),(52,34,0,0,0,'-'),
 (50,32,1,3,0,'-'),(51,33,1,1,0,2),(51,33,0,1,1,3),
 (51,33,0,1,0,2),(51,33,0,1,1,5),(51,33,0,1,1,4)])
print('Synthetic data only. Columns: double, ranks A and M8, dim S6, directions, second lifts, first obstruction.')
for j,(name,forms) in enumerate(cases):
    for double in ([False,True] if j in (1,4,5) else [False]):
        nodes=([(0,2)]+[(i,1) for i in range(1,17)] if double
               else [(i,1) for i in range(1,19)])
        obj=sample(forms,nodes,(1,2))
        result=obj.check()
        block=trial(obj,6) if len(obj.tangents)==1 else '-'
        assert (*result,block)==next(answers)
        print(name,double,*result,block,flush=True)
assert next(answers,None) is None
try:gst([1]*16)
except ValueError:pass
else:raise AssertionError('invalid input accepted')
print('Nine incidence systems checked. Invalid GST model input rejected.')
# R is normalized so its third component has constant coefficient one.
obj=sample(cases[3][1],[(i,1) for i in range(1,19)],(1,2))
v,=obj.tangents
assert v[0]
v=v/v[0]
row=[pol(x) for x in (t**6+3*t**4,-4*t**3,1+3*t**2,0)]
assert obj.matrix(6)*Matrix([x for p in row for x in coeffs(p,7)])==zeros(38,1)
Q,tests=obj.three(v,row)
c=Q.nth(17)
print('Plane example: degree',Q.degree(),'leading coefficient',c)
assert Q.degree()==17 and tests[0]==c
assert c*413639548442218787281476572143152==-14402480017721725
