"""Independent symbolic checks of the degree-29 substitutions in Section 3."""
import limit
import sympy as S
t,a,b,c,d,e,s,v=S.symbols('t a b c d e s v')
B1=1+a*t+b*t**2
B2=1+c*t+d*t**2
U1=40*a-e+40*b*t
U2=40*c+e+40*d*t
Q=S.expand(U1*B2-U2*B1)
assert Q==S.expand(40*(a-c)-2*e+(40*(b-d)-e*(a+c))*t-e*(b+d)*t**2)
assert S.cancel((40+e*t)/(t*B1)-2/t-38/t+U1/B1)==0
assert S.cancel((40-e*t)/(t*B2)-2/t-38/t+U2/B2)==0
print("Inverted chart and normalized residual pair verified.")

# Treat jets as independent. The two differences obey X-Y=t*Q^2.
X,Y0,q,Xd,qd=S.symbols('X Y0 q Xd qd')
Y=X-t*q**2
Yd=Xd-q**2-2*t*q*qd
N=3*(X*(q+2*t*qd)-t*Xd*q)+2*Y0
assert S.expand(3*(X*Yd-Y*Xd)-2*Y0*q+q*N)==0
assert 2*38**2-3*38==2774
print("Wronskian numerator and normalized square constant verified.")

# Formal E = U1*B2 - U2*B1 - q. Both V equations and the second
# differential equation are checked as polynomial identities.
A,B,H,K,T,Td,DQ=S.symbols('A B H K T Td DQ')
P=t*q**2*T
Pd=(q**2+2*t*q*DQ)*T+t*q**2*Td
def V(C,R):
    return (70*C*q-10*t*C*DQ+t*R*q)*T-6*t*C*q*Td
V1,V2=V(A,H),V(B,K)
E=H*B-K*A-q
assert S.expand(B*V1-A*V2-P-t*q*T*E)==0
assert S.cancel(6*Pd-(76/t+H/A+2*DQ/q)*P+q*V1/A)==0
rhs=(38/t-H/A+DQ/q)*P+(H/A+2*K/B)*B*V1
target=(38*q*q+t*q*DQ)*T+H*V2+2*K*V1
assert S.cancel(rhs-target-H*t*q*T*E/A)==0
assert all(S.gcd(6*k*(70-6*k),10007)==1 for k in range(1,16))
print("Both equations, the two V expressions and all fifteen pivots verified.")
