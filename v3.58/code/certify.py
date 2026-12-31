"""Ball arithmetic checks for GST v3.58."""
from math import comb, factorial
import resource
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS, (min(v for v in (soft, hard, 27_500_000_000) if v >= 0), hard))
from flint import ctx, acb, arb

if not __debug__:
    raise SystemExit("Enable assertions.")
ctx.prec = 192

def coefficient(k):
    b = lambda j: arb(comb(2*j, j))/4**j
    h = lambda j: (2*j+1)*b(j)
    t = (1-arb(2)**(-k-1))*arb(k+2).zeta()*h(k-1)
    for j in range(1, k):
        t += (-1)**j*b(j)*h(k-1-j)*sum(
            arb(comb(j, l)*2**(j-l))/(j+l)**(k+2) for l in range(j+1))
    return factorial(k-1)*t

def transition(x):
    def curve(t, analytic):
        p = 1 / (1+(x*(1-t*t)).exp())
        u = (1-t)/2
        w = t*p
        v = 2*u / (1-w + ((1-w)**2 + 4*w*u).sqrt(analytic=analytic))
        return 2*(w*v - u*(1-w*(1-v)).log(analytic=analytic)
                  - (1-u)*(1+w*v).log(analytic=analytic))
    # Only the inner integration variable needs the analytic flag.
    return 4*x*acb.integral(curve, 0, 1) + 2*(1+(-x).exp()).log()

def polynomial(n, coeff):
    # A disk inside the right half plane and a smaller sampling circle.
    c = arb(n) + arb(3)/8
    radius = c * 3/4
    H = arb(5)/8
    q = H/radius
    outer = c+radius
    M = (5*outer**(n+2)/(c-radius) +
         sum(coeff[k]*outer**(n+1-k) for k in range(1,n+1)))/coeff[n+1]
    L = 16
    while True:
        ratio = q*(1+arb(1)/L)**3
        if ratio < 1 and 2*M*L**3*q**L/(1-ratio) < arb('1e-28'):
            break
        L += 2
        assert L <= 400
    roots = [(acb(2*j)/L).exp_pi_i() for j in range(L)]
    grid = []
    for j in range(L//2+1):
        x = c + H*roots[j]
        val = transition(x)
        for k in range(1,n+1):
            val = x*val - coeff[k]
        val = x*val/coeff[n+1]
        assert val.is_finite()
        grid.append(val)
    # Complete the DFT by complex conjugation.
    poly = []
    for k in range(L):
        s = sum((1 if j in (0,L//2) else 2)*(v*roots[(-j*k)%L]).real
                for j,v in enumerate(grid))
        poly.append(s/L)
    derivatives = [poly]
    for j in range(3):
        derivatives.append([i*a for i,a in enumerate(derivatives[-1]) if i])
    def G(u, j=0):
        assert abs(u) <= 1
        v=arb(0)
        for a in reversed(derivatives[j]):
            v = v*u+a
        return (v+arb(0,'1e-28'))/H**j
    return c, H, L, G

def isolate(f, left, right, iterations):
    assert f(left)<0 and f(right)>0
    for _ in range(iterations):
        mid = (left + right)/2
        val = f(mid)
        if val<0:
            left = mid
        elif val>0:
            right = mid
        else:
            break  # retain both certified endpoints if the midpoint is inconclusive
    assert f(left)<0 and f(right)>0
    return left.union(right)

def decimal_box(x, digits):
    unit = 10**digits
    a = int((x*unit).floor().unique_fmpz())
    assert arb(a)/unit < x and x < arb(a+1)/unit
    sign = '-' if a < 0 else ''
    return sign + f'{abs(a)//unit}.{abs(a)%unit:0{digits}d}'

def verify(n,C):
    c,H,L,G=polynomial(n,C)
    l = isolate(lambda u:G(u),arb(-1),arb(1),81)
    r = isolate(lambda u:G(u)-1,arb(-1),arb(1),81)
    a,b=c+H*l,c+H*r
    d=b-a
    assert 0<d and d<1
    B0=d-1/G(l,1)
    B1=d-1/G(r,1)
    assert G(l,1)>0 and G(r,1)>0
    assert G(l,2)>0 and G(r,2)<0
    assert B1<0
    crosses = n==2 or n>=9
    assert B0<0 if crosses else B0>0
    curvatures=[]
    for j in range(64):
        u = l+(r-l)*arb(j).union(arb(j+1))/64
        y = G(u,3)
        assert y < 0, (n,j,u,y)
        curvatures.append(y.upper())
    def chord(t):
        return G(l+(r-l)*t)-t
    assert chord(arb(1)/2)>0
    tau='NA'
    if crosses:
        root = isolate(chord,arb(1)/4096,arb(1)/16,48)
        tau = decimal_box(root, 11)
        if n==2:
            assert root > arb('.03')
        elif n==12:
            assert arb('.004')<root and root<arb('.005')
        else:
            assert root<arb('.004')
    else:
        root = isolate(lambda t:-chord(t),-arb(1)/16,-arb(1)/4096,48)
    assert max(curvatures) < -arb(1)/100
    row = [n,L,decimal_box(a,13),decimal_box(b,13),decimal_box(B0,10),
           decimal_box(B1,10),decimal_box(root,11),tau]
    print(','.join(map(str,row)),flush=True)
    return root,d

if __name__=='__main__':
    C = [0]+[coefficient(k) for k in range(1,51)]
    assert all(x>0 for x in C[1:])
    print('N,L,z_left_floor13,z_right_floor13,Hprime0_floor10,Hprime1_floor10,theta_floor11,tau_floor11')
    tau, gaps = {}, {}
    for n in range(1,50):
        tau[n],gaps[n] = verify(n,C)
    assert tau[1]<tau[4]<tau[3]<0 and tau[1]<-arb(1)/20
    assert tau[1]<tau[2]>tau[3]>tau[4]
    assert all(tau[n]<tau[n+1] for n in range(4,12))
    assert gaps[1]<gaps[2]>gaps[3]
    assert all(gaps[n]<gaps[n+1] for n in range(3,49))
    h = 1/(arb(50)+arb(1)/2)
    assert gaps[49] < 1-arb(8)/405*h**2-arb(9)/1000*h**3
    assert tau[9]<tau[10]<tau[11]<tau[12]<tau[2]
    assert all(tau[n]>tau[n+1] for n in range(12,49))
    assert tau[49]>arb(8)/135/(arb(50)+arb(1)/2)
