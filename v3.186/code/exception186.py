"""Check the two endpoint coefficient formulas and determinant over Q."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import prod
from sympy import symbols, diff, cancel, together, expand


def check_operators():
    p, r, s, m, t = symbols("P1 P2 P3 m kappa")

    def apply_sum(f):
        # D_* acting on f K_m, after division by K_m
        return m*p*f-r*diff(f, p)-2*s*diff(f, r)

    elem2 = m*(m-t)*(p**2-r)/2
    elem3 = m*(m-t)*(m-2*t)*(p**3-3*p*r+2*s)/6
    second = apply_sum(m*p)
    third = apply_sum(second)
    assert cancel(second/m-2*elem2/(m-t)-(m-1)*r) == 0
    assert cancel(third/m-3*apply_sum(elem2)/(m-t)
                  +3*m*elem3/((m-t)*(m-2*t))-(m-1)*(m-2)*s) == 0


def coefficients(a, b, A, B):
    e, m = 2*a, 2*b
    L = a-B
    u = L*(m-A)
    t = m/e

    def ratio(j):
        return prod((L-i)*(m-A-i*t)/(m-i*t) for i in range(j))

    b1, b2, b3 = (ratio(i) for i in (1, 2, 3))
    s2 = (b1*(u-1)-m*b2)/(m-1)
    s3 = (2*b1*(u-1)*(u-2)-3*m*b2*(u-2)+m**2*b3)/(2*(m-1)*(m-2))
    return (cancel(-(e*A+m*(s2-L))/2), cancel((e*A+m*(s3-L))/3))


def check_identity():
    a, b, A, B = symbols("a b A B")
    c, d = coefficients(a, b, A, B)
    C, D = coefficients(b, a, B, A)
    k = A*(a+B)
    q = 2*(a*b-a*A-b*B)
    # Second-order correction from the moment calculation
    assert cancel((k+2*c)*(2*a-1)*(2*b-1)-k*(q+k)) == 0
    det = (k+2*c)*(D-d)-(2*c+3*d)*(C-c)
    difference = 6*(2*a-1)*(2*b-1)*det + (k+2*c)*(a+1)*(b+1)
    num, den = together(difference.subs(B, (a*A+1)/b)).as_numer_denom()
    assert expand(den) != 0 and expand(num) == 0


if __name__ == "__main__":
    check_operators()
    check_identity()
    print("Endpoint operators, second-order coefficient and consecutive determinant PASS")
