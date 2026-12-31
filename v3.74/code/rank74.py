"""GST v3.74. Rational univariate input in a chart preserving degree six."""
from base71 import E, coprime, pol, solve_constants, x
from rank73 import scaled, system


def classify(M):
    """Precondition: M is the 24-by-6 global matrix after the constant test."""
    if M.shape != (24, 6):
        raise ValueError("24 rows and six columns required")
    r = M.rank()
    if r < 5:
        raise ArithmeticError("rank below five contradicts the input hypotheses")
    return ("completion" if r == 5 else "global"), r


def decide(data):
    """Return (stage, global rank), using no local Hankel rank computation."""
    if set(data) != set(E):
        raise ValueError("ten keys (i,j) with 1 <= i < j <= 5 required")
    b = {e: pol(data[e]) for e in E}
    if any(p.degree() != 6 for p in b.values()) or not coprime(b.values()):
        raise ValueError("pairwise coprime sextics required")
    c = solve_constants(b)
    if c is None:
        return "constants", None
    return classify(system(b, scaled(b, c), (1, 2)))
