"""Sign tests for the support of the gcd of a nonzero admissible row.

This checks the six affine cofactors, including zeros at endpoints, using
the six cuts of the real line. No realization or approximate root is used.
Run from an extracted distribution with python3 -B code/extras.py.
"""
import limit
from itertools import combinations, product
from sympy import symbols, expand, cancel

# For each cut, signs of I,L at the four marks in the fixed order A,G,K,B.
SIGNS = {
    'AGKB': ('++++','++++'),
    'BAGK': ('---+','++++'),
    'GKBA': ('++++','+---'),
    'ABGK': ('+---','-++-'),
    'BGKA': ('+---','---+'),
    'GKAB': ('-++-','---+'),
}
# Cofactors u,v,r,s are monic, c and d have unspecified leading terms.
# A letter indicates which two cofactors must vanish at the double mark.
TIED = dict(H='vs', I='ud', J='ur', L='vc', N='rd', O='sc')
MARKS='AGKB'


def sign(b):
    return 1 if b else -1


def affine(order):
    """Monic affine polynomial signs in A,G,K,B order.

    The zero has nine possible positions, in one of the five open gaps
    or exactly at one of the four marks. Constant nonzero sign vectors
    also occur with an exterior zero.
    """
    for pos in range(9):
        yield tuple((i>pos)-(i<pos) for i in (2*order.index(m)+1 for m in MARKS))


def invert(z):
    return tuple(-x for x in z)


def samples(order, data):
    I,L=([sign(h=='+') for h in s] for s in data)
    g,k=L[1],I[2]
    assert L[1]==L[2] and I[1]==I[2]
    # lambda has sign -g*k by evaluation at zero.
    # A(0)B(0) and A(1)B(1) have the same sign.
    ab=sign(order.index('A')<order.index('G'))*sign(order.index('B')<order.index('G'))
    eps={m:-sign(order.index(m)>order.index('G'))*I[i]*L[i]
         for i,m in ((0,'A'),(3,'B'))}
    assert (eps['A'],eps['B']) == ((1,-1) if order in ('AGKB','BGKA') else (-1,1))
    assert ab == -g*k
    monic=list(affine(order))
    arbitrary=set(monic)|{invert(z) for z in monic}
    assert len(set(monic))==9 and len(arbitrary)==16
    for u,v,r,s in product(monic,repeat=4):
        # beta(0) and beta(1) are nonzero.
        if not v[1] or not u[2] or r[1]!=g*v[1] or s[2]!=k*u[2]:
            continue
        if any(r[i]!=s[i] for i in (0,3)):
            continue
        c=(eps['A']*u[0],-v[1],-g*s[2],eps['B']*u[3])
        d=(eps['A']*v[0],k*r[1],u[2],eps['B']*v[3])
        if c not in arbitrary or d not in arbitrary:
            continue
        z=dict(u=u,v=v,r=r,s=s,c=c,d=d)
        roots={}
        for letter,(x,y) in TIED.items():
            if 0 in z[x] or z[y] not in (z[x],invert(z[x])):
                continue
            if y in 'rs' and z[x]!=z[y]:
                continue
            i=monic.index(z[x])
            assert i%2==0
            roots[letter]=i//2
        bg=r[1]*g*k*ab
        bk=s[2]*g*k*ab
        yield z,roots,bg,bk


def run():
    singles=set()
    pairs=set()
    count=[0,0]
    total=0
    for order, data in SIGNS.items():
        for z,roots,bg,bk in samples(order,data):
            total+=1
            for x in roots:
                if x in 'IL' and '-' in data['IL'.index(x)]:
                    continue
                if x in 'IL':
                    count['IL'.index(x)]+=1
                    # If I contributes and q is its root, c(q)v(q)<0.
                    # If L contributes and q is its root, d(q)u(q)>0.
                    # Insert q in the appropriate gap of the affine signs.
                    if not single_compatible(order,roots[x],z,x):
                        continue
                singles.add(x)
            for x,y in combinations('HJNO',2):
                if x not in roots or y not in roots:
                    continue
                if len(set(TIED[x]+TIED[y]))<4:
                    continue
                a,b=z[TIED[x][0]],z[TIED[y][0]]
                # beta is monic cubic. Dividing out the two distinct roots
                # of Gamma gives a monic linear form nonzero at G and K.
                if (bg*a[1]*b[1], bk*a[2]*b[2])==(1,-1):
                    continue
                # NO forces r-s=2D=4(r-s) with r!=s.
                if x+y=='NO':
                    continue
                # HJ forces r=u,s=v and b-a=-2.
                if x+y=='HJ' and order.index('A')<order.index('B'):
                    continue
                pairs.add(x+y)
    print('Six charts,',6*9**4,'monic sign assignments,',total,'pass the affine tests.')
    assert total==224
    assert singles==set('HJNO')
    assert not pairs
    assert count==[15,15]
    print('Assignments for I and L before the root sign tests:',*count)
    print('Neither I nor L can occur in Gamma. No pair inside H,J,N,O remains.')
    print('Possible nonempty supports, without existence claims: F H J N O FH FJ FN FO')


def single_compatible(order,gap,z,x):
    """Check both possible nonzero signs at the additional root."""
    def possible(name):
        seq=[z[name][MARKS.index(m)] for m in order]
        for candidate in (-1,1):
            values=seq[:gap]+[candidate]+seq[gap:]
            # A rising sequence comes from a positive slope, a falling
            # one from a negative slope. Constants permit equal signs.
            if values==sorted(values) or (name in 'cd' and values==sorted(values,reverse=True)):
                yield candidate
    if x=='I':
        return any(a*b<0 for a,b in product(possible('c'),possible('v')))
    return any(a*b>0 for a,b in product(possible('d'),possible('u')))


def catalogue(path):
    """Recover endpoint signs by counting marks of a quadratic to the right."""
    observed = set()
    rows = path.read_text(encoding='ascii').splitlines()
    assert len(rows)==76
    for row in rows:
        profile, word = row.split()
        assert profile == '110002122212122'
        a,b=word.upper().split('M')
        chart=b+a
        if chart.index('K') < chart.index('G'):
            chart=chart[::-1]
        order=''.join(x for x in chart if x in MARKS)
        def signs(q):
            return ''.join('+-'[chart.split(m)[1].count(q)%2] for m in MARKS)
        assert all(signs(h)=='++++' for h in 'FHJNO')
        observed.add((order,signs('I'),signs('L')))
    assert observed=={(o,i,l) for o,(i,l) in SIGNS.items()}
    print('Endpoint signs from 76 input words match the six chart rows.')


def algebra():
    """Verify the cofactor subtractions and the two last evaluations."""
    F,G,H,I,J,K,L,N,O,u,v,r,s,c,d=symbols('F G H I J K L N O u v r s c d')
    w1=-u*F*G*H*L*N*O
    w2=-v*F*I*J*K*N*O
    th3=-r*F*H*I*K*L*O
    th4=-s*F*G*I*J*L*N
    assert expand(th4-w2 - F*I*J*N*(v*K*O-s*G*L))==0
    assert expand(th3-w1 - F*H*L*O*(u*G*N-r*K*I))==0
    assert expand(th3-th4 + F*I*L*(r*H*K*O-s*G*J*N))==0
    assert expand(2*w1-th3 - F*H*L*O*(r*K*I-2*u*G*N))==0
    assert expand(th4-2*w2 - F*I*J*N*(2*v*K*O-s*G*L))==0
    # W1 and W13 agree at a,b, as do W2 and W24.
    assert cancel(w1/(F*H*I*J*N) + u*G*L*O/(I*J))==0
    assert cancel(w2/(F*H*J*L*O) + v*I*K*N/(H*L))==0
    # At a contributing I root, u=0 and d=k*u as polynomials.
    # First cancel u before evaluation and then use beta*Z=0.
    k,l=symbols('k l')
    assert cancel((u*G*N-r*K*u**2)/u).subs(u,0)==G*N
    Nq=k*J/G
    Oq=H*K*Nq/(G*J)
    sGL=2*v*K*Oq
    assert cancel((v*K*Oq-sGL)/H + k*v*K**2/G**2)==0
    # At a contributing L root, v=0 and c=l*v as polynomials.
    assert cancel((v*K*O-s*G*v**2)/v).subs(v,0)==K*O
    Oq=l*H/K
    Nq=G*J*Oq/(H*K)
    rKI=2*u*G*Nq
    assert cancel((u*G*Nq-rKI)/J + l*u*G**2/K**2)==0
    # Simultaneous H,J contributions give u=r=t-q and v=s=t-p.
    # Eliminate D by r-s=2D. Then b-a=(v-u)+2D-2.
    t,p,q=symbols('t p q')
    U=R=t-q
    V=S=t-p
    D=(R-S)/2
    assert expand((V-U)+2*D-2)==-2
    assert expand(-2*p + 2*q - 1 + D - (3*(q-p)/2-1))==0
    print('Seven cofactor identities, two cancellations and two rational root tests verified.')
    print('HJ forces b-a=-2 and lambda=3*(q-p)/2-1.')


if __name__=='__main__':
    from pathlib import Path
    catalogue(Path(__file__).resolve().parents[1]/'data'/'survivors.txt')
    algebra()
    run()
