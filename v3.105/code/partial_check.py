"""Exact checks for the two partial quadratics and the final interpolation."""
import limit
import csv
from collections import Counter
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
ORDER = "ABFHIJLNO"
REFLECT = str.maketrans("ABFHIJLNO", "BAFJLHION")
t, a, q, u, i, j, k = sp.symbols("t a q u i j k")
P = (t-a)*(t-1)
PF = P*(t-q)**2
R = t**2+i*t+j


def exact_quotient(numerator, divisor):
    # All rational denominators are cleared before this division.
    num = sp.Poly(numerator, t, domain=sp.ZZ[a, u, i, j, k, q])
    den = sp.Poly(divisor, t, domain=num.domain)
    return num.exquo(den).as_expr().expand()


def partial_I():
    # (22), (24): R is O. Work with u O(u) times Y and D.
    scale = u*R.subs(t, u)
    c = PF.subs(t, u) - u*scale
    Y = (2*t*(t*scale+c)*R - scale*PF).expand()
    assert exact_quotient(Y + scale*PF, t*R) == (2*t*scale+2*c).expand()
    D = exact_quotient(t*(t*scale+c)*R - scale*PF, t-u)
    assert ((Y - scale*PF) - 2*(t-u)*D).expand() == 0
    assert sp.degree(D, t) == sp.degree(D, q) == 2
    at_zero = D.subs(q, 0)
    assert at_zero.subs(t, 0) == 0
    assert (u*at_zero.coeff(t, 1)+j*c.subs(q, 0)).expand() == 0
    assert (c.subs(q, 0)-u**2*(P-R).subs(t, u)).expand() == 0

    # (25)-(26): specialize O=P+k(t-u), now using u as denominator.
    O = P+k*(t-u)
    uc = q**2-2*q*u
    assert (PF.subs(t, u)-(u**2+uc)*O.subs(t, u)).expand() == 0
    uD = exact_quotient(t*(u*t+uc)*O - u*PF, t-u)
    assert (uD-u*k*(t-q)**2-q**2*O).expand() == 0
    disc = sp.discriminant(uD, t).expand()
    assert disc.coeff(q, 0) == disc.coeff(q, 1) == 0
    assert (disc.coeff(q, 2)+4*k*u*O.subs(t, 0)).expand() == 0


def partial_O():
    # (22), (27): R is I. Use u j I(u) times the two coefficients.
    Iu = R.subs(t, u)
    scale = u*j*Iu
    d = -a*q**2*u*Iu
    c = -j*PF.subs(t, u)+a*q**2*Iu
    Y = (2*(c*t+d)*R+scale*PF).expand()
    assert exact_quotient(Y-scale*PF, R) == (2*(c*t+d)).expand()
    D = exact_quotient((c*t+d)*R + scale*PF, t*(t-u))
    assert (Y+scale*PF-2*t*(t-u)*D).expand() == 0
    assert sp.degree(D, t) == sp.degree(D, q) == 2
    assert (D.coeff(t, 2)-scale).expand() == 0
    C, B, A = (D.coeff(q, h) for h in range(3))
    assert sp.degree(B, t) <= 1 and sp.degree(A, t) <= 1
    # (28): the cleared discriminant equals scale^2 times disc_q D.
    disc = sp.Poly((B**2-4*A*C).expand(), t, domain=sp.ZZ[a, u, i, j])
    quotient, rem = disc.div(sp.Poly(R, t, domain=disc.domain))
    assert rem.is_zero and disc.degree() == 3 and quotient.degree() == 1


def records(name):
    with (ROOT/name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def signs():
    # (23): monic quadratics have positive sign when an even number of
    # their simple roots lie to the right. The gap at q must be exterior.
    rows = records("results/f_assignments.tsv")
    assert len(rows) == 212
    for row in rows:
        w = row["order"]
        assert w.index("G") < w.index("K")
        assert not w.index("G") < w.index("q") < w.index("K")
        for pos, label in enumerate(w):
            right = w[pos+1:]
            if label == "I":
                assert right.count("O") % 2 == 0
                assert w.split("G")[1].count("O") % 2 == 0
            elif label == "O":
                assert w.index("A") < pos < w.index("K")
                assert right.count("I") % 2 == 0


def filter_check():
    source = records("results/motion.tsv")
    assert len(source) == 358
    vectors = {(int(r["epsilon"]), r["motion_"+ORDER]): r["reason"]
               for r in source}
    assert len(vectors) == len(source)
    assert {z for z, why in vectors.items() if why == "special"} == {
        (1, w) for w in ("001202221", "001212220", "001222012", "001222102")}
    free = {z for z, why in vectors.items() if why == "free"}
    assert Counter(e for e, w in free) == {0: 109, 1: 42}
    rows = records("results/final.tsv")
    assert len(rows) == len(free) == 151
    removed = {}
    tally = Counter()
    for row in rows:
        ep, word = int(row["epsilon"]), row["motion_"+ORDER]
        free.remove((ep, word))
        m = dict(zip(ORDER, map(int, word), strict=True))
        full = "".join(x for x in ORDER if m[x] == 2)
        assert row["full"] == full
        assert not ({"H", "N"} <= set(full) or {"J", "O"} <= set(full))
        # Use the original chart and then its image under (12)(34).
        outcomes = []
        for perm in (str.maketrans("", ""), REFLECT):
            y = {x: m[x.translate(perm)] for x in ORDER}
            singleton = "A".translate(perm)
            if ep:
                if y["A"] and y["I"]+y["O"] == 0:
                    outcomes.append("double-"+singleton)
            elif len(full) == 3 and m["F"] == 0:
                assert y["A"] == y["B"] == 1
                stationary = [2-y[x] for x in "IOJL"]
                if sum(stationary) >= 3 and 1 in stationary:
                    outcomes.append("fixed-"+singleton)
        why = outcomes[0] if outcomes else "retained"
        assert row["result"] == why, word
        if why == "retained":
            assert ep or m["F"] or len(full) > 3
            tally[ep, len(full)] += 1
        else:
            removed[ep, word] = why
    assert not free
    assert {w: r for (e, w), r in removed.items() if e} == {
        "111202210": "double-A", "111222001": "double-B"}
    assert sum(1 for e, w in removed if not e) == 8
    assert tally == {(0, 3): 20, (0, 4): 77, (0, 5): 4,
                     (1, 3): 28, (1, 4): 12}


if __name__ == "__main__":
    signs()
    partial_I()
    partial_O()
    print("Both partial identities, discriminants and 212 sign records verified.")
    filter_check()
    print("Four special cases and all 151 final rows verified. Retained 101 and 40.")
