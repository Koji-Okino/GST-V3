"""Full integer interpolation of the two p=q determinants."""
from pq128 import matrix, minor, det, stored, check_gcd, Poly, fmpz

def interpolate(values,k):
    assert len(values)==1121 and k in (1103,1107)
    lo = -(k+1)//2
    fact = choose = fmpz(1)
    weights = []
    for i in range(k+1):
        weights.append((-1)**(k-i)*choose*values[lo+i])
        fact *= max(1,i)
        choose = choose*(k-i)//(i+1)
    def tree(a,b):
        if a==b:
            return Poly([-lo-a,1]),Poly([weights[a]])
        m=(a+b)//2
        l,s=tree(a,m)
        r,t=tree(m+1,b)
        return l*r,l*t+r*s
    num = tree(0,k)[1]
    f = num//fact
    assert fact*f == num and all(f(n)==values[n] for n in range(-560,561))
    return f

def evaluate(n):
    return det(A,n)

if __name__=='__main__':
    import argparse, multiprocessing
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,choices=range(1,6),default=1,
                        help='More than one process requires fork support.')
    jobs=parser.parse_args().jobs
    L=matrix()
    for i in range(2):
        A,k=minor(L,i)
        nodes=range(-560,561)
        if jobs==1:
            values={n:evaluate(n) for n in nodes}
        else:
            with multiprocessing.get_context('fork').Pool(jobs) as pool:
                values=dict(zip(nodes,pool.imap(evaluate,nodes)))
        f=interpolate(values,k)
        assert f==stored(i)
        print('Minor',i,'nodes',k+1,'additional checks',1120-k,'matched coefficients',f.degree()+1,flush=True)
    check_gcd()
