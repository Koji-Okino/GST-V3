"""GST v3.61. Finite comparison certificates for 2 <= j <= 50."""
import resource
import sys
from math import comb, factorial
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")
from flint import arb, acb, ctx
ctx.prec = int(sys.argv[1]) if len(sys.argv)>1 else 256
assert ctx.prec >= 256

def coefficient(k):
    # The moment formula in GST v3.58, Section 6.
    b = [arb(comb(2*j,j))/4**j for j in range(k)]
    h = [(2*j+1)*b[j] for j in range(k)]
    t = h[k-1]*(1-arb(2)**(-k-1))*arb(k+2).zeta()
    for j in range(1,k):
        t += (-1)**j*b[j]*h[k-1-j]*sum(
            arb(comb(j,i)*2**(j-i))/(j+i)**(k+2) for i in range(j+1))
    return factorial(k-1)*t

def real_F(x):
    # GST v3.58 (6) for real x > 0. The integration variable is complex
    # when acb.integral requests analyticity on a complex neighborhood.
    def integrand(t, analytic):
        u = (1-t)/2
        w = t/(1+(x*(1-t*t)).exp())
        v = 2*u/(1-w+((1-w)**2+4*w*u).sqrt(analytic=analytic))
        return (w*v-u*(1-w*(1-v)).log(analytic=analytic)
                -(1-u)*(1+w*v).log(analytic=analytic))
    val = 8*x*acb.integral(integrand,0,1)+2*(1+(-x).exp()).log()
    assert val.is_finite() and val.imag.contains(0)
    return val.real

# Integer inputs are only proposals. Each row is certified below.
# j, first accessible gap, center times 10^11, witness times 10^4
rows = """
2 1 557841521981 0
3 1 723059233046 0
4 1 879330188434 0
5 1 1029776702391 0
6 1 1175675886054 0
7 1 1317975390020 0
8 2 1413548049763 145735
9 2 1550255197370 159428
10 2 1684964547022 172923
11 2 1817963142135 186243
12 2 1949477832465 199412
13 2 2079690683600 212449
14 2 2208749984580 225369
15 2 2336778175837 238184
16 2 2463877624210 250906
17 2 2590134884997 263543
18 2 2715623891050 276101
19 3 2802594092636 284041
20 3 2926515175408 296454
21 3 3049848269747 308808
22 3 3172634853366 321106
23 3 3294911738869 333351
24 3 3416711776968 345548
25 3 3538064429165 357700
26 3 3658996238273 369808
27 3 3779531218147 381877
28 3 3899691178949 393907
29 3 4019496000511 405900
30 3 4138963863566 417860
31 3 4258111446529 429787
32 3 4376954093890 441683
33 4 4460757450069 449551
34 4 4578877928765 461378
35 4 4696738167564 473179
36 4 4814349126022 484954
37 4 4931721013197 496705
38 4 5048863357819 508433
39 4 5165785070231 520138
40 4 5282494497255 531822
41 4 5398999470940 543484
42 4 5515307352025 555127
43 4 5631425068771 566750
44 4 5747359151788 578355
45 4 5863115765318 589942
46 4 5978700735429 601511
47 4 6094119575470 613063
48 4 6209377509118 624599
49 5 6291760976870 632448
50 5 6406595917501 643943
""".strip().splitlines()

c = [0] + [coefficient(k) for k in range(1, 51)]
assert all(c[k] > 0 for k in range(1,51))
assert all(c[k] < k*c[k-1] for k in range(2,51))
step = arb(1)/10**12
unit = arb(1)/10**11
bound = 10**8
error = arb(0, bound*step**2)

def H(j, x):
    v = real_F(x)
    for i in range(1, j):
        v = x*v - c[i]
    return v*x/c[j]

def jet(j, x):
    assert x-step > j
    a, b, e = (H(j, x+t) for t in (-step, 0, step))
    return b, (e-a)/(2*step)+error, (a+e-2*b)/step**2+error

def denom(j, d, x):
    return d*c[j-d]*x**(d-1)/c[j]

def fixed(v, places=8):
    s = 10**places
    n = int((v*s).floor().unique_fmpz())
    assert arb(n)/s < v < arb(n+1)/s
    return str(n//s) + "." + str(n%s).zfill(places)

assert len(rows) == 49
print("j,D_j,q_center_1e11,M_next_floor8,witness_1e4,A_witness_floor8")
for index, line in enumerate(rows, 2):
    j,d,q,w = map(int,line.split())
    assert index == j and 1 <= d < j
    assert d == 1 + sum(j >= jump for jump in (8,19,33,49))
    l,r = (q-2)*unit, (q+2)*unit
    a,b,k = jet(j, l)
    e,f,g = jet(j, r)
    assert l*k-(d-1)*b < 0 < r*g-(d-1)*f
    # Transfer the first derivative and H from l to the full bracket.
    width = 4*unit
    deriv = b + arb(0,width*(abs(k)+bound*width))
    assert deriv < 0 and a-width*abs(deriv)>1
    value = -deriv/denom(j,d,l.union(r))
    assert 0 < value < 1
    witness = "NA"
    if d > 1:
        x = arb(w)/10000
        ax,bx,_ = jet(j,x)
        v = -bx/denom(j,d-1,x)
        assert ax>1 and v>1
        witness = fixed(v)
    else:
        assert w == 0
    print(j,d-1,q,fixed(value),w,witness,sep=",",flush=True)
