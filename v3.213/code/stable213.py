"""Coefficients of the stable rational bound, computed without ranks."""
from pathlib import Path
from runpy import run_path
from functools import cache
coefficient=run_path(str(Path(__file__).resolve().with_name("sign213.py")))["coefficient"]

@cache
def series(h,extra):
    parts=(2,)+tuple(range(1,h-3))+extra
    a=[1]+[0]*42
    for i in parts:
        for j in range(i,len(a)):a[j]+=a[j-i]
    return a

def terms(d,h,u):
    def term(w,*a):return series(h,a)[w] if w>=0 else 0
    return term(u+d+1,1,h-2), term(u+2*d+1,h-3,h), term(u,2,4)+term(u-3,2,4)

def lower(d,h,u):
    a,b,c = terms(d,h,u)
    return a-b-c

families = 0
for d,H,start,j,a in [(4,7,24,9,7),(4,9,12,10,3),(4,11,12,11,1),
                      (5,7,28,11,21),(5,8,17,11,3)]:
    assert start+1>=8+d+1 and 2*(start+1)>8+3*d
    vals=[lower(d,H,u) for u in range(-2*d-1,9)]
    assert next((i-2*d+2,b) for i,b in enumerate(vals) if b>0)==(j,a)
    for u, value in enumerate(vals, start=-2*d-1):
        assert value == coefficient(start,H,d,u)
        families += 1
    print("d H p_min j a vector",d,H,start,j,a,*vals)

count=0
for H in (7,8,9,11,15):
    for d in (0,1,3,4,5,9):
        p=max(8+d,(8+3*d)//2)
        for u in (-2*d-1,-1,0,3,7,8):
            assert coefficient(p,H,d,u)==lower(d,H,u)
            count+=1
print("Stable counts compared with full products",count)

assert families == 94
print("All five family vectors compared with full products", families)
for u in range(5,9):
    a,b,c = terms(5,8,u)
    assert a-b-c == coefficient(17,8,5,u)
    print("Example (57)", u,a,b,c,a-b-c)
