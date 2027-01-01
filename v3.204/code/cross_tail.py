from tail204 import *
from itertools import combinations

def laplace(mat):
    prev={():A**0}
    n=len(mat)
    for j,row in enumerate(mat,1):
        nxt={}
        for c in combinations(range(n),j):
            nxt[c]=sum((-1)**(j-k-1)*row[i]*prev[c[:k]+c[k+1:]] for k,i in enumerate(c))
        prev=nxt
    return prev[tuple(range(n))]

def check_pair():
    shifted_sum=h-2*X
    shifted_product=h*h*y-h*X+X**2
    p0,p1=2,shifted_sum
    for j in range(2,7):
        p0,p1=p1,shifted_sum*p1-shifted_product*p0
        assert h*center(j)==a*p1+(h*v-X)**j+(h-2*a-1)*(-X)**j
    for b in (0,1):
        for j in range(1,8):
            lhs=binary(j,b)-h*(h+j)*v*binary(j-1,b)
            rhs=sum(comb(j-1,l-1)*X**(j-l)*prod(h+k for k in range(l+1,j+1))*tail(l,b) for l in range(1,j+1))
            assert lhs==rhs
    print("Five centered moments and fourteen inverse tail translations verified.")

def main():
    check_pair()
    for s in range(1,8):
        mat, cols=matrix(s)
        n=len(cols)
        for ids in [range(n)]+([range(n-1)] if s>=5 else [])+([[0,1,2,4,5,6,7,8]] if s==7 else []):
            tmp=[mat[i][:len(ids)] for i in ids]
            assert laplace(tmp)==determinant(tmp)
            print(s,len(ids),"OK",flush=True)
if __name__=='__main__':main()
