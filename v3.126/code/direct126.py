"""Second computation of the two long resultants without interpolation here."""
import limit
from eliminate126 import compute, interpolate, fmpz_poly
def direct(a,b):
    poly=a.resultant(b,'w')
    by_degree=[0]*(int(poly.degrees()[0])+1)
    for (z,s,w,r),v in poly.to_dict().items():
        assert s==w==r==0
        by_degree[int(z)]=int(v)
    return fmpz_poly(by_degree)
if __name__=='__main__':
    A,B,C=compute()
    for f in (B,C):
        observed=direct(A,f)
        expected=interpolate(A,f)
        assert observed==expected
        print('FLINT multivariate resultant equals interpolated polynomial in all',observed.degree()+1,'coefficients.')
