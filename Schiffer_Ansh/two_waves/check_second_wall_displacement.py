"""Check both quadratic Taylor equations and the last compatibility test. Requires sympy."""
import sympy as s

t,z,k,kd,q,qd,A,Ad,P,Pd,E,J,r,wS,wB,x2,y2,e=s.symbols(
    "t z k kd q qd A Ad P Pd E J r wS wB x2 y2 e")
# k=kappa, kd=kappa', qd=q', P=B', Pd=B'', J=z^e, r=S'.
# The logarithmic derivative E'/E is g. Use one scalar row.
g=s.symbols("g")
dx = -k*t*E + t**2*E**2*x2
dy = P/J*t*E + t**2*E**2*y2
Vw = -J*A/P
Vww = -J*((e/z-Pd/P)*A + Ad)/P**2
physical = q*dx + qd*dx**2/2 + t*E*(k*q+dx*(k*qd+(kd+k*g)*q-r*wS))
remote = Vw*dy + Vww*dy**2/2 + t*E*(A+dy*wB)
assert s.expand(physical).coeff(t,1)==s.expand(remote).coeff(t,1)==0
alpha = -z*x2+k*z*kd+k*k*z*g
beta = z*J*y2/P+(e-z*Pd/P)/(2*J)
assert s.simplify(-z*s.expand(physical).coeff(t,2)/E**2 -
                  (q*alpha+k*k*z*qd/2-z*k*r*wS))==0
assert s.simplify(-z*s.expand(remote).coeff(t,2)/E**2 -
                  (A*beta+(z*Ad/2-z*P*wB)/J))==0

# Top derivative at each order is obtained from a geometric inverse.
x=s.symbols("x")
R1=1/(1+x)
R2=s.Rational(1,2)/(1+x/2)
disp=s.series((R1-R2)*x/2,x,0,5).removeO()
shape=s.series(R1-R2,x,0,5).removeO()
ratios=[-disp.coeff(x,m)/shape.coeff(x,m) for m in (2,3)]
assert ratios==[s.Rational(3,7),s.Rational(7,15)]
assert ratios[1]-ratios[0]==s.Rational(4,105)
print("Both second trace equations passed. Incompatible leading ratios:",ratios)
