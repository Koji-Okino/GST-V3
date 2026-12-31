"""Symbolic checks for the two profiles and the worked example at row 9."""
import limit
from itertools import combinations
from pathlib import Path

from sympy import cancel, expand, symbols

LETTERS = "ABCDEFGHIJKLMNO"
SPLITS = [(j,) for j in range(5)] + list(combinations(range(5), 2))
P = "110002112221222"
Q = "110002122212122"
A, B, F, G, H, I, J, K, L, M, N, O = symbols("A B F G H I J K L M N O")
t = symbols("t")
DATA = Path(__file__).resolve().parents[1] / "data" / "survivors.txt"


def zero(expr):
    assert cancel(expr) == 0, expr


def values(b):
    assert len(b) == 5 and sum(b) == 0
    return {name: sum(b[i] for i in indices)
            for name, indices in zip(LETTERS, SPLITS)}


def check(profile, b, factors, degree):
    v = values(b)
    d = dict(zip(LETTERS, map(int, profile)))
    assert "".join(c for c in LETTERS if d[c] and not v[c]) == factors
    assert sum(d[c] for c in factors) + degree == 9


def first_profile():
    # Swap labels 3 and 4 and reverse traversal from positive A.
    swap = str.maketrans("GHJKNOghjkno", "HGKJONhgkjon")
    words = []
    for word in ("AGJhLBJ", "AGJhNNLBJ"):
        reverse = word[:1] + word[:0:-1].swapcase()
        words.extend([word, word.translate(swap), reverse, reverse.translate(swap)])
        before, after = word.upper().split("H")
        assert after+before in ("LBJAGJ", "NNLBJAGJ")
    rows = [line.split() for line in DATA.read_text(encoding="ascii").splitlines()]
    assert sorted(words) == sorted(w for profile, w in rows if profile == P)
    check(P, (0, 0, 0, 1, -1), "ABFGJO", 0)
    check(P, (0, 0, 1, 0, -1), "ABFHKN", 0)
    check(P, (1, 0, 0, 0, -1), "BIJKM", 0)
    check(P, (0, 1, -1, -1, 1), "AJKNO", 0)
    check(P, (0, 0, 1, -1, 0), "ABFILM", 0)
    check(P, (1, -1, 0, 0, 0), "FMNO", 1)
    check(P, (0, 1, -1, 0, 0), "AHIJO", 1)
    check(P, (0, 1, 0, -1, 0), "AGIKN", 1)
    lam, m, h, a = symbols("lambda m h a")
    w = A*B*F*t*J*O
    z = lam*A*B*F*K*N
    x = B*I*J*K*M
    y = z + w - A*J*K*N*O
    R = (B*F*t - K*N)/I
    S = (lam*B*F - J*O)/(t*I)
    zero(y - z - A*J*O*I*R)
    zero(y - w - A*K*N*t*I*S)
    zero(I*(lam*R - t**2*S) + (z-w)/(A*B*F))
    low = expand((1+t)*(t**2-h*t+m))
    linear = low.coeff(t, 0) + t*low.coeff(t, 1)
    zero(linear - (m+(m-h)*t))
    zero(linear.subs(t, -1) - h)
    # At L, solve successively for JO, KN and J using y=0, z=w and x=z.
    zero(2*z - A*J*K*N*O - A*K*N*(2*lam*B*F-J*O))
    zero((z-w.subs(t, -1))/(A*B*F) - (lam*K*N + J*O))
    zero((x-z)/(B*K) - (I*J*M-lam*A*F*N))
    zero(R.subs({t: -1, K: -2*B*F/N}) - B*F/I)
    endpoint = cancel(w.subs(t, -1)/(F*M*N*O))
    zero(endpoint + A*B*J/(M*N))
    endpoint = cancel(endpoint.subs(J, lam*A*F*N/(I*M)))
    zero(endpoint + lam*A**2*B*F/(I*M**2))
    endpoint = endpoint.subs({lam: h*I/(B*F), A: a-1, M: 1+h+m})
    zero(endpoint + (1-a)**2*h/(1+h+m)**2)
    zero((1+h)**2 - 4*h - (1-h)**2)
    print("Profile I: split factors, linear coefficients and endpoint identities verified.")


def worked_example():
    # Visible pole G occupies both ends of the affine chart.
    t2, t3, t4, t5, t6 = symbols("t2:7")
    p, q, r, s, u, w, v, z = symbols("p q r s u w v z")
    table = [
        ((0, 1, -1, 0, 0), "AHIJO", [], 1),
        ((1, 0, 0, -1, 0), "BHJLN", [], 1),
        ((0, 1, -1, 1, -1), "AJLMO", [(p, 3, 5)], -2),
        ((0, 1, 1, -1, -1), "AKLMN", [(q, 0, 2), (r, 3, 5)], -1),
        ((1, -1, 0, -1, 1), "FHLO", [(s, 4, 5)], -2),
        ((1, -1, 0, 1, -1), "FIKO", [(u, 1, 4), (w, 5, 7)], 1),
        ((1, -1, 1, 0, -1), "FIJN", [(v, 1, 4)], -1),
        ((1, 0, 1, -1, -1), "BHIMN", [(z, 3, 6)], 1),
    ]
    profile, word = DATA.read_text(encoding="ascii").splitlines()[8].split()
    assert (profile, word) == (Q, "AFFmBKg")
    marks = word.swapcase()
    assert marks == "affMbkG"
    trace = dict(zip("AFMBK", [0, t2+t3, t4, t5, t6]))
    trace.update(zip("HIJLNO", symbols("hH hI hJ hL hN hO")))
    sigma = symbols("sigma1:6")
    total = 0
    for b, factors, roots, c in table:
        check(profile, b, factors, len(roots))
        val = values(b)
        assert val["G"]
        samples = [(0, -val["G"])]
        for i, letter in enumerate(marks, 1):
            y = val[letter.upper()]
            if y:
                samples.append((i, y if letter.isupper() else -y))
        forced = [(i, j) for (i, y), (j, yy) in zip(samples, samples[1:])
                  if y*yy*(-1)**(j-i-1) < 0]
        assert forced == [(i, j) for _, i, j in roots]
        Z = sum(trace[c] for c in factors) + sum(root for root, _, _ in roots)
        total += c*(val["G"]*Z - sum(a*h for a, h in zip(b, sigma)))
    b6, b7 = table[5][0], table[6][0]
    b34 = tuple(y-x for x, y in zip(b6, b7))
    assert b34 == (0, 0, 1, -1, 0)
    check(profile, b34, "ABFILM", 0)
    # On 0<t<t4, ignoring the shared F and the roots u,v, the factors
    # to the right are B and M for T34, K and w for P6, and none for P7.
    signs = []
    for b, factors, right in [(b34, "ABFILM", 0), (b6, "FIKO", 1), (b7, "FIJN", 0)]:
        assert "F" in factors
        right += sum(letter in factors for letter in "MBK")
        signs.append(values(b)["G"]*(-1)**right)
    # If u<t<v, dividing the terms T34, P6, -P7 by delta gives these signs.
    assert all(x > 0 for x in signs)
    gaps = (4*(t3-t2) + 2*(t4-t3) + 3*(p-t3) + t5-p + t2-q + t5-r
            + 2*(t5-s) + w-t5 + t4-v + 2*(z-t3) + u-v)
    zero(total - gaps)
    print("Row 9: eight factor lists, forced intervals, signs and weighted sum verified.")


def second_profile():
    check(Q, (0, 0, 1, 0, -1), "ABFHKN", 0)
    check(Q, (0, 0, 0, 1, -1), "ABFGJO", 0)
    check(Q, (0, 0, 1, -1, 0), "ABFILM", 0)
    check(Q, (1, 0, 0, -1, 0), "BHJLN", 0)
    check(Q, (0, 1, -1, 0, 0), "AHIJO", 0)
    check(Q, (1, -1, 0, 0, 0), "FMNO", 2)
    check(Q, (1, -1, 0, -1, 1), "FHLO", 1)
    check(Q, (1, -1, 1, 0, -1), "FIJN", 1)
    z, w = A*B*F*H*K*N, A*B*F*G*J*O
    x, y = w-B*H*J*L*N, z-A*H*I*J*O
    delta = x-y
    C = (A*I*O-B*L*N)/F
    D = delta/(F*N*O)
    W = (delta-w)/(F*H*L*O)
    Z = (delta+z)/(F*I*J*N)
    m = (H*K*N-G*J*O)/(I*L)
    zero(z-w - m*A*B*F*I*L)
    zero(N*O*D - (H*J*C-m*A*B*I*L))
    zero(L*O*W - (J*C-A*B*K*N))
    zero(I*N*Z - (H*C+A*B*G*O))
    zero(I*L*W*Z + A**2*B**2*G*K - C*D)
    # At G we have delta=z. At K we have delta=-w.
    zero((z/(F*H*L*O)).subs(K, -1) + A*B*N/(L*O))
    zero((2*z/(F*I*J*N)).subs(K, -1) + 2*A*B*H/(I*J))
    zero((-2*w/(F*H*L*O)).subs(G, 1) + 2*A*B*J/(H*L))
    zero((-w/(F*I*J*N)).subs(G, 1) + A*B*O/(I*N))
    # At G use x=z and y=0. At K use x=0 and y=w.
    at_g, at_k = {G: 0, K: -1}, {G: 1, K: 0}
    zero((x-z).subs(at_g)/(B*H*N) - (A*F-J*L))
    zero(y.subs(at_g)/(A*H) + B*F*N + I*J*O)
    zero(x.subs(at_k)/(B*J) - (A*F*O-H*L*N))
    zero((y-w).subs(at_k)/(A*J*O) + B*F + H*I)
    zero((B*F*N+I*J*O).subs(F, J*L/A)*A/J - B*L*N - A*I*O)
    zero((A*F*O-H*L*N).subs(F, -H*I/B)*B/H + A*I*O + B*L*N)
    ratio = {O: -B*L*N/(A*I)}
    zero((-A*B*N/(L*O)).subs(ratio) - A**2*I/L**2)
    zero((-A*B*O/(I*N)).subs(ratio) - B**2*L/I**2)
    a, b, i, l, omega, zeta = symbols("a b i l omega zeta")
    contact = expand((t*t+i*t+I)*(t*t+l*t+L)*(omega-t)*(t-1+zeta)
                     + (t-a)**2*(t-b)**2*t*(t-1))
    zero(contact.coeff(t, 6))
    zero(contact.coeff(t, 5) - (omega-zeta-2*a-2*b-i-l))
    print("Profile II: split factors, contact identity and endpoint evaluations verified.")


if __name__ == "__main__":
    first_profile()
    worked_example()
    second_profile()
