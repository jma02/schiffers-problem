"""Symbolic checks for two-levels-at-a-branched-center.md (requires SymPy).

These test the leading commutator, its reduction on the two equations,
the coefficient normalization and the derivative bound at the outer wall.
"""
import sympy as sp

x, s, t, omega = sp.symbols("x s t omega", real=True)
q, b, C, L, r, mu, T, M = sp.symbols("q b C L r mu T M", positive=True)
a = sp.Function("a")(s)
B = sp.Function("B")(s)
J, G = sp.sin(q*omega), sp.cos(q*omega)
X = (x/t)**2+1-a**2-B*G
Y = -2*a*x/t+B*J
bracket = sum(X.diff(p)*Y.diff(z) - X.diff(z)*Y.diff(p)
              for p, z in [(x, s), (omega, t)])
at_one = sp.expand(bracket.subs(t, 1))
formula = (-4*a.diff(s)*(x**2+a**2) + 2*B.diff(s)*J*x
           + 2*q*B*G*x**2 - 2*a*B.diff(s)*G + 2*q*a*B*J*x)
assert sp.expand(at_one-formula) == 0
reduced = at_one.subs({B.diff(s): -(b+q*a)*B, G: (x**2+1-a**2)/B,
                       J: 2*a*x/B})
identity = (2*q*x**4 + (2*q-2*b*a-4*a.diff(s))*x**2
            + 2*a*(b+q*a)*(1-a**2)-4*a**2*a.diff(s))
assert sp.expand(reduced-identity) == 0
print("Leading commutator and reduced polynomial agree.")

# The logarithmic row weight must normalize the leading shift.
n = sp.symbols("n", positive=True)
chi = (n*sp.log(n/M)-n+M)/mu
scale = C*sp.exp(q*r+q*chi.diff(n))/n**2
ratio = (scale*(mu*T)**2/C).subs(r, sp.log(M/(mu*T))/mu).subs(q, 2*mu)
assert sp.simplify(ratio) == 1

# Differentiate the predicted leading integral for the outer trace.
v = sp.symbols("v", positive=True)
antiderivative = sp.sqrt(C)*sp.exp(L)*v**mu/mu
assert sp.simplify(antiderivative.diff(v)-sp.sqrt(C)*sp.exp(L)*v**(mu-1)) == 0
predicted = sp.sqrt(C)*sp.exp(mu*r-b*L/2)/mu
assert sp.simplify(antiderivative.subs(v, sp.exp(r-L))/predicted.subs(b, 2*mu-2)) == 1
print("Row normalization and outer-wall constant agree.")
