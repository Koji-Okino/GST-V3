"""Coefficient and rational interval checks for the final 112 orders."""
from fractions import Fraction
import sympy as sp


def verify():
    t, h, k, U, V, p, q, xi, eta = sp.symbols(
        't h k U V p q xi eta', real=True)
    I = sp.I

    def same(left, right):
        assert sp.factor(left - right) == 0, sp.factor(left-right)

    def cubic(x, y, scale, mu):
        length = x*x + y*y
        s = 2*x*y/length
        gamma = (y*y - x*x)/length
        w = mu*(x - I*y)
        e = mu*scale*(s + I*gamma)
        quadratic = t*t - 2*mu*x*t + length
        numerator = (-mu*(2*y - scale*gamma)*t*t
                     + 2*x*(scale+y)*t - mu*scale*length)
        denominator = t*t - mu*(2*x + scale*s)*t + 2*y*scale - gamma*length
        same(numerator + I*t*denominator, I*(t-w)**2*(t-e))
        same((t-w)*(t-sp.conjugate(w)), quadratic)
        same((t-e)*(t-sp.conjugate(e)), t*t-2*mu*scale*s*t+scale*scale)
        same(s*s + gamma*gamma, 1)
        return numerator, denominator, quadratic, s, gamma

    P, Q, C, s, gamma = cubic(h, U, p, 1)
    cubic(k, V, q, 1)
    R, S, B, H, delta = cubic(k, V, q, -1)
    r, ell = 2*U-p*gamma, 2*V-q*delta
    W, Z = h*h+U*U, k*k+V*V
    X, Y = ell*(t-xi)*C, -r*(t-eta)*B
    kappa = sp.Symbol('kappa')
    residual = t*Q*S - P*R - (t-kappa)*B*C
    same(residual.subs(t, 0), W*Z*(kappa+p*q))
    same(sp.expand(residual).coeff(t, 4), kappa-p*s+q*H+r*ell)
    # Compare the constant and quadratic coefficients after multiplication
    # by t^2-1, using the original constant and fourth-degree terms.
    xdiff = P*S+t*R*Q-(t*t-1)*X
    ydiff = R*Q+t*P*S-(t*t-1)*Y
    same(xdiff.subs(t, 0), W*(-p*S.subs(t, 0)-ell*xi))
    same(ydiff.subs(t, 0), Z*(q*Q.subs(t, 0)+r*eta))
    same(sp.expand(xdiff).coeff(t, 4), 2*k*(q+V)-ell*p*s-r+ell*xi)
    same(sp.expand(ydiff).coeff(t, 4), 2*h*(p+U)-r*q*H+ell-r*eta)
    same(Q.subs(t, 0), p*r+gamma*(p*p-W))
    same(2*h*(p+U)-r*p*s, s*gamma*(p*p-W)+2*h*(U*(1+gamma)-p*gamma))
    same(-q*Q.subs(t, 0)-2*h*(p+U)+r*(p*q+p*s-r*ell)-ell,
         (q+s)*gamma*(W-p*p)-ell*(1+r*r)-2*h*(U*(1+gamma)-p*gamma))
    same(sp.discriminant(P,t), 4*U**2*((p-U)**2+h*h-U*U))
    # In the positive case use X(1)=-Y(1) and X(-1)=Y(-1).
    same((X.subs(t, 1)/X.subs(t, -1))*(-Y.subs(t, -1)/Y.subs(t, 1)),
         (1-xi)/(-1-xi)*(1+eta)/(1-eta)*C.subs(t, 1)/C.subs(t, -1)
         * B.subs(t, -1)/B.subs(t, 1))
    print("Cubic and coefficient identities verified for both signs.")


def rectangles():
    maxima = []
    count = 0
    for i in range(21, 45):
        y0, y1 = Fraction(i, 30), Fraction(i+1, 30)
        for j in range(30):
            a0, a1 = Fraction(j, 30), Fraction(j+1, 30)
            count += 1
            H = 2*a1/(1+a1*a1)
            delta = (1-a0*a0)/(1+a0*a0)
            T = delta+y1*H-(y0+y1**(-3))/(4*H)
            if T <= 0:
                continue
            upper = a1*T*(1+T/2)/y0**3
            assert upper < Fraction(91, 100)
            maxima.append((upper, i, j))
    best, i, j = max(maxima)
    assert count == 720 and (i, j) == (27, 21)
    assert best == Fraction(10913385035385981580721, 12035785115970572140800)
    print(f"{count} rectangles, {len(maxima)} with T > 0.")
    print(f"Maximum upper bound {best} at ({i}, {j}).")


if __name__ == '__main__':
    verify()
    rectangles()
