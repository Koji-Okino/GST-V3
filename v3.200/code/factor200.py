"""GST v3.200, s=11. Compare two gap lists and two quadratic bases.

The full C++ transcript consists of H M Q cap followed by the two
residues for each l=1,...,cap, in ascending order. Fields use one
space, each oriented case ends in LF. The digest covers every field.
"""
from pathlib import Path
from runpy import run_path
here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))

import hashlib
from math import gcd, isqrt
import os
import subprocess
import tempfile

P, R = 2147483647, 2147483629
modulus = P*R
for prime in (P, R):
    assert all(prime % i for i in range(2, isqrt(prime)+1))
inv = [0] + [pow(i, -1, modulus) for i in range(1, 4096)]
fact = [1]
for i in range(1, 4096):
    fact.append((fact[-1]*i) % modulus)


def factors():
    # In contrast to the A,B enumeration in C++, choose Q first.
    # The least nonnegative j with jb = Q mod a gives the smallest
    # semigroup element of this residue class. Below it, Q is a gap.
    for a in (13, 14):
        for b in range(a+1, 265):
            if gcd(a, b) != 1:
                continue
            inverse = pow(b, -1, a)
            records = []
            for Q in range(b+1, a*b-a-b+1):
                j = Q*inverse % a
                if Q >= j*b:
                    continue
                A, rem = divmod(j*b-Q, a)
                B = a-j
                assert not rem and 0 < A < b and 0 < B < a
                assert Q == a*b-A*a-B*b
                if A*B + min(a*A, b*B) > a+11:
                    records.append((A, B, Q))
            for _, _, Q in sorted(records):
                yield a, b, Q, 11
                if b-a < 11:
                    yield b, a, Q, 11-(b-a)


def shifted(H, M, Q, cap):
    # Equation (38) in the shifted basis (beta=0), without t! scaling.
    # Use the product modulus to check both primes in the same pass.
    r = H*M-H-M-Q
    table = []
    for j in range((r-1)//2+1):
        d = r-2*j
        f = [0]*(H+2)
        if j:
            last = table[-1]
            f[0] = (H*(d+1)*(d+2)*last[0] - 2*last[2]*inv[H]) % modulus
        else:
            f[0] = 1
        for t in range(1, min(d, H)+1):
            val = (H+1-t)*(r-M*(t-1))*f[t-1]
            if j:
                val += 2*j*((t+1)*last[t+1] - H*(d+2-t)*last[t])
            f[t] = val*inv[t] % modulus
        table.append(f)
    for l in range(1, cap+1):
        u, odd = divmod(r-l, 2)
        # Expand (M_2-x^2)^u. Restore the factorial in each term.
        sums = [0, 0]
        for j in range(u+1):
            weight = fact[u]*invfact[j]*invfact[u-j] % modulus
            if (u-j) % 2:
                weight = -weight
            for k in range(odd+1):
                sums[k] += weight * table[j][l+k] * fact[r-2*j-l-k]
        z = sums[0]
        if odd:
            assert u > 0
            z = ((Q+2-H+2*l)*z+(l+1)*sums[1])*inv[2*u]
        yield z % P
        yield z % R


invfact = [pow(v, -1, modulus) for v in fact]


def verify(lines):
    digest = hashlib.sha256()
    stats = {(a, case): [0, 0] for a in (13, 14) for case in ("a", "b")}
    low, high = 4096, 0
    odd = sampled = comparisons = 0
    for index, (line, expected) in enumerate(zip(lines, factors(), strict=True), 1):
        line = line.replace(b"\r\n", b"\n")
        digest.update(line)
        H, M, Q, cap, *values = map(int, line.split())
        assert (H, M, Q, cap) == expected
        assert len(values) == 2*cap
        assert all(0 < x < P for x in values[::2])
        assert all(0 < x < R for x in values[1::2])
        a = min(H, M)
        counts = stats[a, "a" if H == a else "b"]
        counts[0] += 1
        counts[1] += cap
        r = H*M-H-M-Q
        assert 13 <= r < 4096 and r >= cap+2
        low, high = min(low, r), max(high, r)
        odd += (cap + 1-r%2)//2
        # Every D=b, all small r, both extreme weights, and a fixed
        # stride in the combined list of oriented cases.
        if H > M or r <= 40 or r == 3141 or index % 4093 == 0:
            assert values == list(shifted(H, M, Q, cap)), expected
            sampled += 1
            comparisons += cap
    assert digest.hexdigest() == "0c27e4fe0d393532d26c1760ec5c8fbac3c466fc8301b60e743ac1246078f8e1"
    assert (low, high) == (13, 3141)
    assert list(stats.values()) == [[159463,1754093],[730,3520],[80923,890153],[323,1872]]
    total = sum(n for _, n in stats.values())
    assert index == 241439 and total == 2649638
    print("s=11, d=2, b<265. The two gap enumerations agree.")
    print("a D factors tests")
    for (a, case), counts in stats.items():
        print(a, case, *counts)
    print("Factors, scalars, even, odd, min r, max r:", index, total, total-odd, odd, low, high)
    print("Nonzero at each prime:", total, "primes:", P, R)
    print("Shifted comparison, factors, scalars, residues:", sampled, comparisons, 2*comparisons)
    print("Full transcript SHA-256:", digest.hexdigest())


def main():
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/("factor.exe" if os.name == "nt" else "factor")
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                        str(here/"factor200.cpp"), "-o", str(exe)], check=True)
        with subprocess.Popen([str(exe)], stdout=subprocess.PIPE) as child:
            try:
                verify(child.stdout)
            finally:
                child.stdout.close()
            assert child.wait() == 0


if __name__ == "__main__":
    main()
