"""Local checks for the Laurent meridian proof. Requires sympy and mpmath."""
import sympy as sy
import mpmath as mp

x, r, k, a, p, s, t, X, Y, z = sy.symbols("x r k a p s t X Y z", nonzero=True)
U = sy.Function("U")(x,r)
def wave(u):
    return sy.diff(u, x, 2) + sy.diff(u, r, 2) + k**2*u
assert sy.simplify(wave(r*U) - r*(wave(U)+2*sy.diff(U,r)/r)) == 0
assert sy.diff(a/(z-a), a).simplify() == z/(a-z)**2
P = sy.exp(a*X-p*Y/a)
assert sy.simplify((sy.diff(P, a)/P).subs(p,-a**2) - X + Y) == 0
assert sy.simplify(sy.diff((X-Y)*sy.exp(a*(X+Y)),X,Y)-a**2*(X-Y)*sy.exp(a*(X+Y))) == 0
n = sy.Symbol("n", positive=True)
psi = sy.Function("psi")(s)
B = sy.exp(n*psi)
assert sy.simplify((-2*sy.diff(B,s)-B)/(n*n*B) + 2*sy.diff(psi,s)/n + 1/n**2) == 0
assert sy.expand((a*z*t-X/z/t)*(a*z/t-X*t/z) - a**2*z**2 - X**2/z**2 + a*X*(t**2+t**-2)) == 0
mp.mp.dps = 42
for b in [-2,0,1,3]:
    A = abs(b)+mp.mpf("2.125")
    g = lambda l: mp.exp((A+1j*l)**2/2)/(A+b+1j*l)**2
    left = mp.quad(g, [-24,-8,0,8,24])/(2*mp.pi)
    right = mp.quad(lambda q: q*mp.exp(-b*q-q*q/2), [0,mp.inf])/mp.sqrt(2*mp.pi)
    assert abs(left-right) < mp.mpf("1e-28")
print("Axial substitution, second pole and residue, four Gaussian tests, barrier, angular split passed.")
