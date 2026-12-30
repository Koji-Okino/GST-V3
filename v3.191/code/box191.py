"""Generate the precise remaining mixed search region, grouped by i,j.
Counts are upper bounds on the number that could violate the criterion.
"""
from math import gcd
from bisect import bisect_left
from array import array
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

def main():
    total=0
    mx=[0]*7
    units={}
    print('i j count e_max m_max r_max')
    for i in range(1,118):
        for j in range(1,117):
            k=(i+1)*(j+1)
            if k<6: continue
            u=i+1
            w=2*i+j*(2*i+1)*u+(j*(j-1)//2)*(u*u+(u%2))
            a=(i+j)*(i+j+1)
            ymin=max(7,j+3)
            ymax=min(203,5+a+min(i,j)*(min(i,j)+1))
            if i>=7: ymax=min(ymax,120)
            upper=5+w
            if k>=120 or j>=7: upper=min(upper,120)
            count=E=M=R=0
            for e in range(ymin,ymax):
                hi=upper
                if e>=2*i+max(5,j): hi=min(hi,5+a+j*(j+1))
                if e>=4*i+max(5,j): hi=min(hi,5+a+i*(i+1))
                m0=max(e+1,(80-i*e)//j+1,(i+1)*e//(e-2-j)+1)
                # Exclude intervals where both 2(q+6)<=3m and q+6<=2e.
                x=e-j-1
                y=(i+1)*e-6
                m0=max(m0,1+min((2*e+y)//x,(2*y)//(2*x-3)))
                if hi<=m0: continue
                if e not in units: units[e]=array('H',(u for u in range(e+1,28805) if gcd(e,u)==1))
                L=units[e]
                v=bisect_left(L,hi)
                w0=bisect_left(L,m0)
                if v==w0: continue
                count+=v-w0
                m=L[v-1]
                r=i*e+j*m
                q=e*m-e-m-r
                assert q>m and r>80 and hi<=28805 and not (3*(q+6-m)<=q+6<=2*e)
                E=e;M=max(M,m);R=max(R,r)
                mx=list(map(max,mx,[e,m,q,r,i,j,k]))
            if count:
                print(i,j,count,E,M,R)
                total+=count
    print('total',total,'maxima e m q r i j k',*mx)
if __name__=='__main__':
    main()
