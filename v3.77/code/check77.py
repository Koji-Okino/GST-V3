"""Arithmetic checks for the weighted identities and implementation of GST v3.77.

Point jets, one-row conics and matrix assembly data are separate tests.
None gives an admissible global ten-factor input.
"""
from weighted77 import (V, E, x, weights, degrees, pol, kappa, qforms, matrix, common,
                        best_pairs, check_selection, validate, wronskians,
                        linear_test, wronskian_test)
from itertools import combinations, permutations
from math import prod
from sympy import Matrix, Poly, Rational as R, expand, symbols

if not __debug__:
    raise RuntimeError("Run without -O")


def point_tests():
    # At a regular point choose P_ij=u_i u_j(f_j-f_i). Choose nonzero b_ij
    # values, then c_ij and the b_ij first derivatives to match the P jets.
    # No prescribed-degree realization of these jets is assumed.
    for s in range(1, 21):
        u = {i: R(i+s) for i in V}
        f = {i: R(i**2+s*i) for i in V}
        fp = {i: f[i]**3+s*i for i in V}
        b = {e: R(s+n) for n, e in enumerate(E, 1)}
        c = {(i,j): u[i]*u[j]*(f[j]-f[i])/b[i,j]**2 for i,j in E}
        bp = {(i,j): b[i,j]*((fp[j]-fp[i])/(f[j]-f[i])+i+j)/2 for i,j in E}
        Q = qforms(b,c)
        w = {}
        def pair(p,q):
            return b[p]*b[q], b[p]*bp[q]+bp[p]*b[q]
        for i in V:
            j,k,l,n = (r for r in V if r!=i)
            U,du = pair((j,k),(l,n))
            W,dv = pair((j,l),(k,n))
            Z,dz = pair((j,n),(k,l))
            beta,gamma,theta = c[j,k]*c[l,n],c[j,l]*c[k,n],c[j,n]*c[k,l]
            assert beta*U**2-gamma*W**2+theta*Z**2 == 0
            assert beta*U*du-gamma*W*dv+theta*Z*dz == 0
            w[i] = (-1)**(i-1)*kappa(c,i)*beta*gamma*(du*W-U*dv)/Z
            H = (-1)**(i-1)*Matrix([[1,f[t],f[t]**2,fp[t]] for t in V if t!=i]).det()
            Bi = prod(b[e] for e in E if i in e)
            assert H == 2*prod(b.values())*u[i]**2*w[i]/(prod(u.values())**2*kappa(c,i)*Bi)
        for i,j,k in combinations(V,3):
            assert Q[i,j]*w[k] == Q[i,k]*w[j]-Q[j,k]*w[i]
    print("First-order data at regular points: 20 models, 100 cofactor rows, 200 plane equations.")


def conic_tests():
    X,Y = symbols("X Y")
    # U=F^2-H^2, V=F^2+H^2, Z=2FH of degree m=2r.
    # Permute all three positions and check both coordinate axes.
    for r in range(1,7):
        m = 2*r
        L = (X**m-Y**m, X**m+Y**m, 2*X**r*Y**r)
        assert expand(L[0]**2-L[1]**2+L[2]**2)==0
        for U,W,Z in permutations(L):
            J = Poly((U.diff(X)*W.diff(Y)-U.diff(Y)*W.diff(X))/m,X,Y)
            P = J.exquo(Poly(Z,X,Y))
            assert P.total_degree()==m-2 and P.monoms()==[(r-1,r-1)]
            u,v,z = [pol(t.subs({X:x,Y:1})) for t in (U,W,Z)]
            assert (u.diff()*v-u*v.diff()).exquo(z)==pol(P.as_expr().subs({X:x,Y:1}))
    print("Four-label conics: 36 permutations, 72 order checks at zero and infinity.")


def expect_error(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def assembly_tests():
    cases = [(2,0,0,0,0),(4,2,2,2,2),(8,2,2,2,0),(2,2,2,2,2),
             (0,2,2,2,0),(2,4,2,6,4)]
    count=actions=gcd_count=wr_count=0
    for z in cases:
        a = weights(z)
        A = sum(z)
        d = degrees(a)
        b = {e:pol((x+n)**d[e]) for n,e in enumerate(E,1)}
        c = {e:R(n+1,n) for n,e in enumerate(E,1)}
        P = {(i,j):c[i,j]*b[i,j]**2 for i,j in E}
        P.update({(j,i):-P[i,j] for i,j in E})
        assert sum(d.values())==6*A
        assert sum(d[e] for e in best_pairs(a))>=4*A
        assert sum(d[e] for e in best_pairs(a)[:-1])<4*A
        # Exercise the coefficient assembly before imposing the five
        # Pluecker identities. Compare with direct polynomial operations.
        for T in (best_pairs(a), E):
            assert check_selection(a,b,T)==T
            M = matrix(a,b,c,T)
            assert M.shape==(8*A+5+sum(d[e] for e in T),2*A+5)
            count+=1
            for j0 in (1,2,3):
                coef = [R((n+j0)**j0,n+1) for n in range(M.cols)]
                it = iter(coef)
                s = {i:pol(sum(next(it)*x**j for j in range(2*a[i]+1))) for i in V}
                expected = []
                for i in V:
                    p = sum((P[i,j]*s[j] for j in V if i!=j),pol(0))
                    expected.extend(p.nth(t) for t in range(2*(A-a[i])+1))
                for i,j in T:
                    k = next(t for t in V if t not in (i,j))
                    p = (P[k,i]*s[i]+P[k,j]*s[j]).rem(b[i,j])
                    expected.extend(p.nth(t) for t in range(d[i,j]))
                assert M*Matrix(coef)==Matrix(expected)
                actions+=1
        for g in range(A-1):
            for inf in range(g+1):
                w = {i:pol(x**(g-inf)*(x+i)**(A+a[i]-2-g)) for i in V}
                assert common(a,w)==(pol(x**(g-inf)),inf,g)
                gcd_count+=1
        # Distinct factors for different labels fail the Pluecker test.
        for fun in (validate,linear_test,wronskian_test):
            try:
                fun(a,b,c)
            except ValueError as exc:
                assert "Pluecker" in str(exc)
            else:
                raise AssertionError("negative input unexpectedly accepted")
        if min(z)>0:
            # For all five positions make Z a monomial. The shared factor
            # here is intentional. These only exercise the low-level routine.
            fixed = set()
            for i in V:
                j,k,l,n = (p for p in V if p!=i)
                fixed.update([(j,n),(k,l)])
            fake = {e:pol(x**d[e] if e in fixed else x**(d[e]-1)*(x+2**n))
                    for n,e in enumerate(E,1)}
            w = wronskians(a,fake,c)
            for i in V:
                j,k,l,n = (p for p in V if p!=i)
                U,W,Z = fake[j,k]*fake[l,n],fake[j,l]*fake[k,n],fake[j,n]*fake[k,l]
                multiplier = (-1)**(i-1)*kappa(c,i)*c[j,k]*c[l,n]*c[j,l]*c[k,n]
                assert w[i]*Z==multiplier*(U.diff()*W-U*W.diff())
                wr_count+=1
    print(f"Assembly: {count} matrices, {actions} coefficient comparisons, {wr_count} synthetic Wronskian rows.")
    print(f"Homogeneous gcd tests: {gcd_count}. Rejections at the Pluecker test: {3*len(cases)}.")


def selections():
    a=(4,2,2,2,2)
    d=degrees(a)
    b={e:pol(x**d[e]+n) for n,e in enumerate(E,1)}
    top=best_pairs(a)
    assert len(top)==6 and sum(d[e] for e in top)==48
    T=((1,2),)+top[1:]
    assert sum(d[e] for e in T)==46 and check_selection(a,b,T)==T
    omitted=next(e for e in E if e not in T)
    expect_error(lambda:check_selection(a,{**b,omitted:pol(x**d[omitted])},T))
    assert check_selection(a,{**b,T[0]:pol(x**d[T[0]])},T)==T
    expect_error(lambda:check_selection(a,b,T[:-1]))
    expect_error(lambda:check_selection(a,b,T+T[:1]))
    expect_error(lambda:check_selection((2,)*5,b,best_pairs((2,)*5,6)))
    expect_error(lambda:weights((0,)*5))
    expect_error(lambda:weights((2,2,-1,2,2)))
    expect_error(lambda:pol(1.25*x+2))
    expect_error(lambda:pol("x"))
    other=(8,2,2,2,0)
    assert len(best_pairs(other))==5 and sum(degrees(other)[e] for e in best_pairs(other))==56
    print("Selection sums 48, 46, 56 verified. Eight rejection controls passed.")
    print("Local and synthetic checks only. No positive global example is asserted.")


if __name__=="__main__":
    point_tests()
    conic_tests()
    assembly_tests()
    selections()
