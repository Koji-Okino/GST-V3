"""Comparison of paired C and Laurent C output logs.

Run python -B code/cross205.py results/pair205.log results/laurent205.log
after regenerating the two logs. The pair log includes trailing zeroes.
"""
import sys
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).with_name("limit.py")))

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")


def compare(pair_log, laurent_log):
    paired = {}
    for line in Path(pair_log).read_text(encoding="utf-8").splitlines():
        if line.startswith("M H p q "):
            M, H, p, q, *rest = map(int, line.split()[11:])
            key = tuple(sorted((M, H, q)))
        elif line.startswith("C "):
            row = list(map(int, line.split()[1:]))
            assert len(row) == (M-1)*(H-1)+1
            while not row[-1]:
                row.pop()
            if key in paired:
                assert row == paired[key]
            paired[key] = row
    common = {}
    for line in Path(laurent_log).read_text(encoding="utf-8").splitlines():
        if line.startswith("degrees "):
            key = tuple(sorted(map(int, line.split(" g ")[0].split()[1:])))
            if key in paired:
                row = list(map(int, line.split(" C ")[1].split()))
                assert paired[key] == row
                common[key] = len(row)
    assert {(6, 13, 14), (7, 13, 25), (8, 9, 11), (7, 8, 10), (7, 8, 12),
            (5, 11, 13), (5, 13, 14), (5, 16, 18), (9, 10, 25)} == common.keys()
    assert sum(common.values()) == 313
    print("Degree lists and coefficient counts", sorted(common.items()))
    print("PASS common C vectors, coefficients", len(common), sum(common.values()))


if __name__ == "__main__":
    base = Path(__file__).resolve().parents[1] / "results"
    compare(*(sys.argv[1:] or [base/"pair205.log",base/"laurent205.log"]))

def confirm():

    from math import comb
    from functools import cache
    folder = Path(__file__).resolve().parent
    out = folder.parent / 'results'
    def lines(label):
        return (out/(label+'.log')).read_text(encoding="utf8").splitlines()
    dense, sparse = lines("dense205"), lines("laurent205")
    assert dense[:-1] == sparse[:13] and len(sparse)==18
    print("Full monomial vs recursive Laurent ranks:",len(dense)-1, "series")
    arith = run_path(str(folder/'stable205.py'))
    @cache
    def gaussian(h,p):
        if not h or not p: return [1]
        a=gaussian(h,p-1)+[0]*h
        for i,u in enumerate(gaussian(h-1,p)): a[p+i]+=u
        return a
    def multiplier(M,H,p):
        a=[0]*(M+p*H+1)
        for j in [0,*range(p+1,M),M]:
            for i,u in enumerate(gaussian(H-int(0<j<M),p)): a[i+j]+=u
        return a
    for (M,H,p),expected in zip([(7,15,4),(9,10,5),(11,9,6)],[1949,1771,2965]):
        q=(M-p-1)*H-2*M
        key="degrees %s %s %s "%(M,H,q)
        row,=[s for s in sparse if s.startswith(key)]
        C=list(map(int,row.split(" C ")[1].split()))
        L,full,r=arith["lattice"](M,H,p)
        assert sum(C)==L
        F=(M-1)*(H-1)
        assert len(C)==F-4*sum(j//(M-p-1) for j in range(M))+1 and C[-1]==1
        # [M+H choose M]_x/[M+H]_x
        cat=gaussian(H,M).copy()
        for i in range(F+1):
            for j in range(1,M+H): cat[i+j]-=cat[i]
        assert not any(cat[F+1:]) and sum(cat)==full
        diff=cat[:F+1]
        for i,u in enumerate(C): diff[F-i]-=u
        B=multiplier(M,H,p)
        E=multiplier(M,H,p-1)+[0]*H
        for i,u in enumerate(gaussian(H-2,p)): E[2*p+i]+=u
        assert diff[0]==B[0] and not any(diff[len(B):])
        Q=[B[i+1]-diff[i+1]-E[i] for i in range(len(B)-1)]
        assert min(Q)>=0 and sum(Q)==expected==2*comb(H+p-2,p-1)+r
        print(M,H,p,q,'L',L,'correction',r,'dimension',sum(Q),'Q1',*Q)
    print('PASS three cases with M<2p via the reversal formula')
if __name__=="__main__" and len(sys.argv)==1:
    confirm()


def reflection():
    """Check (11) by reversing the missing-set bits at their last hole."""
    out = Path(__file__).resolve().parents[1] / 'results'
    def cases():
        for line in (out/'pair205.log').read_text().splitlines():
            if line.startswith('M H '):
                m,h,p,q,*_ = map(int,line.split()[11:])
            elif line.startswith('C '):
                yield (m,h,p,q),list(map(int,line.split()[1:]))
        for line in (out/'laurent205.log').read_text().splitlines():
            if not line.startswith('degrees '):
                continue
            key = line.split(' g ')[0].split()[1:]
            if len(key)!=3:
                continue
            m,h,q = map(int,key)
            if (m,h) in [(7,15),(9,10),(11,9)]:
                p = m-1-(q+2*m)//h
                yield (m,h,p,q),list(map(int,line.split(" C ")[1].split()))

    count = fixed = 0
    tested = set()
    for (m,h,p,q),C in cases():
        F = (m-1)*(h-1)
        assert len(C)<=F+1 and q==(m-p-1)*h-2*m
        key = (m,h,p)
        assert key not in tested
        tested.add(key)
        holes = [0]
        for j in range(1,F):
            # A new hole requires every nonnegative one-step predecessor
            # to be missing. In particular 0 cannot be a predecessor.
            pred = sum(1<<(j-v) for v in (m,h,q) if j>=v)
            holes += [u | (1<<j) for u in holes if (u&pred)==pred]
        # For nonempty holes the normalized reflection sends gap bits
        # b_i to 1-b_(a-i), a the largest hole. Empty holes are fixed.
        def invariant(u):
            return all(((u>>i)^(u>>(u.bit_length()-i-1)))&1
                       for i in range(u.bit_length()))
        n = sum(map(invariant,holes))
        assert len(holes)==sum(C) and n==sum(C[::2])-sum(C[1::2])
        fixed += n
        count += len(holes)
    assert (len(tested),count,fixed)==(53,85423,3091)
    print("PASS reflection triples, classes, fixed",len(tested),count,fixed)


if __name__=="__main__" and len(sys.argv)==1:
    reflection()
