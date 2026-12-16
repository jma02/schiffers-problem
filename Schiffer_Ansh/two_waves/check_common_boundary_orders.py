"""Boundary orders with common divisors. Requires sympy, numpy and mpmath."""
import sympy as S
from mpmath import mp
import numpy as np

x,t,b,c,e = S.symbols("x t b c e",real=True)
f = S.Matrix([t,x*t+b,x*x*t/2-t**3/6+b*x+c,
              x**3*t/6-x*t**3/6+b*(x*x-t*t)/2+c*x+e])
X,Y = f.diff(x),f.diff(t)
N = S.zeros(4)
for i in range(3):
    N[i+1,i] = 1
assert X == N*f
assert S.simplify(f.diff(x,2)+f.diff(t,2)) == S.zeros(4,1)
q = S.Matrix.hstack(f,X,Y,X.diff(x)-S.I*X.diff(t)).det().subs(x,0)
A,I = S.expand(q).as_real_imag()
assert S.expand(A-b**3+2*b*c*t-e*t*t-b*t**4/3) == 0
assert S.expand(I-b*e-b*b*t*t+(c+t**3/3)**2) == 0
assert S.expand(b*A-t*t*I-(t*(c+t**3/3)-b*b)**2) == 0
first = S.Matrix.hstack(f,Y,X.diff(t),X.diff(t,x))
second = S.Matrix.hstack(f,X,X.diff(x),X.diff(x,2))
params = {x:0,c:b**2/t-t**3/3,e:b**3/t**2-b*t**2}
assert S.simplify(q.subs(params)) == 0
assert S.simplify((X-t/b*f+t**2/b*Y).subs(params)) == S.zeros(4,1)
assert S.factor(first.det().subs(params)) in (b**3/t**2,-b**3/t**2)
assert first.det().subs({x:0,b:0,c:0,t:0,e:1}) != 0
assert S.simplify((Y-f/t).subs({x:0,b:0,c:-t**3/3,e:0})) == S.zeros(4,1)
assert S.simplify(second.det().subs({x:0,b:0,c:-t**3/3,e:0})-t**4) == 0
print("Harmonic Cauchy data, determinants, square and frames passed")


def scale(power,eps):
    # m_i even. h is the angle from the internal ray pi/2. The additional
    # harmonic is rho^(m_i+1) cos((m_i+1)h), zero on the original rim.
    orders = (2,4,6,8)
    rho = eps**power
    u,v = mp.mpf("0.8"),mp.mpf("-0.64")
    W = mp.matrix([[mp.mpf(n)**j for j in range(1,5)] for n in orders])
    row = mp.matrix([mp.exp(eps*u*n)*mp.sin(eps*v*n) +
                     rho*n**power*mp.exp(eps*u*(n+1))*mp.cos(eps*v*(n+1))
                     for n in orders])
    scaled = mp.lu_solve(W,row)
    B,C,E = [int(power == j) for j in (2,3,4)]
    target = (v,u*v+B,u*u*v/2-v**3/6+B*u+C,
              u**3*v/6-u*v**3/6+B*(u*u-v*v)/2+C*u+E)
    return max(abs(scaled[i]/eps**(i+1)-target[i]) for i in range(4))


mp.dps = 95
for power in (2,3,4):
    errors = [scale(power,mp.mpf(10)**(-i)) for i in (4,7,10)]
    assert errors[-1] < mp.mpf("1.e-7") and errors[-1] < errors[0]/10000
    print("Scaling power",power,"max error",mp.nstr(errors[-1],6))


def winding(orders):
    # Add higher odd orders in physical upper half-plane coordinates.
    z = 0.02*np.exp(1j*np.linspace(0.002,np.pi-0.002,50001))
    def column(j):
        def wave(n):
            return np.prod([n-l for l in range(j)]) * z**(n-j)
        return np.array([wave(n)+(-1)**i*wave(n+1) for i,n in enumerate(orders)])
    F,Fx,H = column(0),column(1),column(2)
    D = np.stack([F.imag,Fx.imag,Fx.real,H.imag-1j*H.real],axis=-1)
    det = np.linalg.det(D.transpose(1,0,2))
    angles = np.diff(np.unwrap(np.angle(det)))
    assert max(abs(angles)) < 0.1
    return sum(angles)/np.pi


for orders in ((2,4,6,8),(2,4,6,10),(3,6,9,12),(2,6,8,12)):
    a1,a2,a3,a4 = orders
    turns = winding(orders)
    print("orders",orders,"change / pi",round(float(turns),5))
    assert abs(turns-(a2-a1+a4-a3-2)) < 0.03
print("Common-ray tests passed")
