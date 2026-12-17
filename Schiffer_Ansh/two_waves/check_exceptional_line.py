"""Coalescing poles at the saddle. Uses mpmath and SymPy."""
import mpmath as m
import sympy as s
m.mp.dps=36
def L(z):
    return m.exp(z*z/2)*m.erfc(z/m.sqrt(2))/2
def shifted(z):
    A=m.mpf('3.5')
    def f(t):
        w=A+1j*t
        return m.exp(w*w/2)*(1/(w+z)-1/(w-z))
    return m.quad(f,[-18,-9,-4,-1,0,1,4,9,18])/(2*m.pi)

for z in [m.mpf(-1),m.mpf('0.25'),m.mpf(0),m.mpc('.3','.8')]:
    assert abs(shifted(z)-L(z)+L(-z))<m.mpf("1.e-29")
for j in range(1,41):
    assert L(m.mpf(j)/10)<L(-m.mpf(j)/10)
a=m.mpc('1.2','-0.5')
assert abs(-a*m.sqrt(2*m.pi)*m.diff(lambda z:L(z)-L(-z),0)-2*a)<1.e-30

t,b,al,be,delta,k=s.symbols("t b al be delta k")
# t=1/N, Delta(Y)=delta+k/Y. Expand y to second order.
y=-al*(b+delta)*t-2*al*be*k*t**2
Y=s.exp(y)/(2*be*t)
err=-s.sinh(y)/(al*t)-delta-k/Y-b
assert s.series(err,t,0,2).removeO().expand()==0
assert s.diff(y,b)==-al*t
print("Both shifted integrals, simple central zero, slope and coordinates passed.")
