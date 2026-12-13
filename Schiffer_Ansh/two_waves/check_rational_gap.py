"""Independent checks for rational-maps-of-the-gap.md. Requires mpmath."""
from fractions import Fraction as F
import mpmath as m

# All example poles are at positive distance from the thickened annulus.
a = F(1, 2)
poles = [0, 3, F(1, 3), F(1, 12)]
margins = [max(F(49, 100)-p, p-F(101, 100)) for p in poles]
assert min(margins) > 0
bound = sum(F(1, 1000) / d**2 for d in margins)
assert bound < 1
assert all(r*r/3 in poles for r in (a, F(1)))
print("Divided difference bound", float(bound), "with both reflected poles")

# Choose two characteristic exponentials, antisymmetrize on X=cY,
# and parametrize the two coordinates by the same meromorphic function.
m.mp.dps = 38
c = m.mpc(".66", ".1")
lam = m.mpf(".23")
eta = m.mpc(".3", ".17")
sigma = -lam/eta
beta = sigma/c
def C(t):
    return 1/(1-t)-1+t*t/8
def dC(t):
    return 1/(1-t)**2 + t/4
def B(t):
    return c*C(t)
def V(s, t):
    return m.exp(eta*B(s)+sigma*C(t)) - m.exp(beta*B(s)+eta*c*C(t))
def Q(r):
    return (eta-beta)*c*dC(r)*m.exp((eta*c+sigma)*C(r))
def J(z):
    return m.hyp0f1(1, -lam*z)

errors = []
for s, t in [(m.mpf(".46"), m.mpf(".21")),
             (m.mpc(".2",".28"), m.mpc("-.13",".2"))]:
    diag = m.quad(lambda r: Q(r)*J((B(s)-B(r))*(C(t)-C(r))), [t, s])
    left = m.quad(lambda r: c*dC(r)*(eta*m.exp(eta*B(r))-beta*m.exp(beta*B(r)))
                  * J((B(s)-B(r))*C(t)), [0,s])
    right = m.quad(lambda r: dC(r)*(sigma*m.exp(sigma*C(r))-eta*c*m.exp(eta*c*C(r)))
                   * J(B(s)*(C(t)-C(r))), [0,t])
    errors += [abs(V(s,t)-diag), abs(V(s,t)-left-right)]
# Test the diagonal Laplace identity and the exact change of base.
for zeta in [m.mpc("3",".5"), m.mpc("4","-.7")]:
    z = m.mpc(".12",".17")
    def H(z):
        return m.exp(eta*z)/(zeta-sigma)-m.exp(beta*z)/(zeta-eta*c)
    changed = m.exp(-lam*z/zeta)*H(0) + m.quad(
        lambda t: m.exp(-lam*(z-t)/zeta) *
        (eta*m.exp(eta*t)-beta*m.exp(beta*t)), [0,z])/zeta
    errors.append(abs(changed-H(z)))
    alpha = -lam*c
    s = zeta+alpha/zeta
    D = zeta-alpha/zeta
    lhs = D*(m.exp(eta*z)-m.exp(beta*z))/(s-c*eta-sigma)
    rhs = zeta*H(z)+c*eta*m.exp(eta*z)/(zeta-c*eta)-c*beta*m.exp(beta*z)/(zeta-c*beta)
    errors.append(abs(lhs-rhs))
print("Checks", len(errors), "largest absolute error", m.nstr(max(errors), 5))
assert max(errors) < m.mpf("1e-32")
