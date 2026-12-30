"""Rational identities in Section 3 with symbolic indices.
Checks the specified algebraic steps. The lifts, the binomial sums
and the minimality arguments are proved in the text.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from sympy import cancel, symbols

i, c, D, n, L, j, mu, lam, r, h, ell = symbols('i c D n L j mu lam r h ell')
a = 1/c
checks = 0


def same(u, v):
    global checks
    assert cancel(u-v) == 0, (u, v)
    checks += 1


# (18) using [1, (50)], S_{c+1}/S_c = 1-ai and n=2i+1+L.
same((1-a*i)/(-L), (a*i-1)/L)
same((2*i+a*i-(2*i+1+L))/(-L), (L+1-a*i)/L)

# (21) divide the first difference by t_h.  For the second sum
# use the difference of h*p_h/c, divided by p_h.
same((h+1)*(j-h-1-c)*((c+h)*(j-h)/((h+1)*(j-h-1-c)))-h*(j-h-c), c*j)
same((c+h)/c-h/c, 1)

# (20) normalize the two convolution differences by e_i*r*p_r.
# beta_j X_j / (e_i*r*p_r) = -1/j. For Theta, use
# p_{r-1}/(r*p_r)=1/(c+r-1).
same((1/j-1/(c*L))*(-j), j/(c*L)-1)
same((1/j-1/(c+r-1))*(-j), j/(c+r-1)-1)

# (22) both sides multiplied by 1+[j=k]. R,S stand for r_j,r_k.
R, S = symbols('R S')
same(n*a*(a-1)+a*((n-j)*R-a*j+j*S-a*(n-j)), a*((n-j)*(R-1)+j*(S-1)))

# (23)-(24). The two values of X_j are enough for these tests.
same((i-c)/(i+c)*(2*i/(c*(2*i-1))-1), (c-i)*(c-2*i/(2*i-1))/(c*(c+i)))


def diff(index, length):
    X = 1 if index == 2*i+1 else (i-c)/(i+c)
    return X*(index/(c+index-i-1)-index/(c*length))


same(a*(2*i*diff(2*i+1, 2*i)+(2*i+1)*diff(2*i, 2*i)),
     2*a*i*(2*c-1)*(i-1)*(2*i+1)/(c*(c+i)*(c+i-1)))
same(a*(2*i+1)*diff(2*i+1, 2*i+1), a*(2*i+1)*((2*i+1)/(c+i)-1/c))

# (26) coefficients of psi_j and psi_{j-ell}*h_ell for 1<=ell<=j.
# The first identity includes the endpoint term from h_0=-lambda.
same((n-j-1)*(j-mu)+a*lam+(n-j-1-a*lam)*(n-j), (n-mu-a*lam)*(n-1-j))
same(-a*(j-ell-mu+ell+1)-a*(n-j-1-a*lam), -a*(n-mu-a*lam))

# (25) compare the factors on both summands of Phi.
gamma = (L+1-a*i)*(L-1)/L
same((L+1-a*i)*(a*i-1)/L, gamma*(a*i-1)/(L-1))
same((L-a*i)*(L+1-a*i)/L, gamma*(L-a*i)/(L-1))

# (27)-(28) at the small boundary. Divide all coefficients by X_M.
A, B = (D-1-c)/(D-1+c), (D+c)/(D-c)
H = 2*D-1
M = c*H
la = M-D+c
p = a/M*((M-1)*B-(M+1)*A)
u = a/(H-1)*((M-1)+M*(c-1)/c*A)
same(a*((M-1)*B*((M+1)/(c*H)-1)+(M+1)*A*((M-1)/(c*H)-1)), p)
same(a*((M-1)*(M/(c*(H-1))-1)+M*A*((M-1)/(c*(H-1))-1)), u)
same(((M-la)*p-(H+1-a*(M-D))*(H-1)/H*u)/la, -2*(D-1)*A/(c*c*H))

# (30) exact inclusion-exclusion before truncation, Y=t^i.
E, T, B, X, Y, P, Z = symbols('E T B X Y P Z')
same(E-E*P*(1-X*Y)*Z-T+P*((T-B)*(1-X*Y)+B*(1-X)),
     (E-T)*(1-P*(1-X*Y)*Z)+P*(T*(1-X*Y)*(1-Z)+X*B*(Y-1)))
assert checks == 18
print('Section 3:', checks, 'rational identities checked with symbolic indices')
