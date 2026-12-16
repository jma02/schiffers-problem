"""Algebra checks for equal-speeds-at-a-simple-pole.md. Requires SymPy."""
import sympy as S

g, a, z, lam, u, A = S.symbols("g a z lam u A")
# In the differential equation z P'' + (g+1)P' + a P = 0, reduce every
# derivative to the two initial symbols P,P'. This works at any z != 0.
p, dp = S.symbols("P Pprime")


def dz(f):
    return S.expand(S.diff(f, z) + dp*S.diff(f, p)
                    - ((g+1)*dp+a*p)*S.diff(f, dp)/z)


def equation(f, m):
    return S.expand(z*dz(dz(f)) + (g+1-m)*dz(f) + a*f)


profile = p
Hs = []
for j in range(14):
    assert equation(profile, j) == 0
    H = S.expand(profile.subs({p: 0, dp: 1})/z)
    if j < 2:
        assert H == j
    else:
        assert (H-(g-j+1)*Hs[-1]+a*z*Hs[-2]).expand() == 0
    Hs.append(H)
    if j:
        assert S.Poly(H, g).LC() == 1
    if j >= 3:
        difference = S.Poly(H.subs(z, lam)-H.subs(z, 1), g)
        assert difference.degree() == j-3
        assert S.expand(difference.LC() + (j-2)*a*(lam-1)) == 0
    new = S.expand((g-j)*profile + z*dz(profile))
    assert (dz(new)+a*profile).expand() == 0
    profile = new
print("Shifted profiles, root recurrence and leading difference through order 13")

# The comparison family w=u/(1+A u^2) absorbs the shared quadratic motion.
assert S.simplify(S.diff(1/(u/(1+A*u**2)), u) - (A-u**-2)) == 0
for j in range(1, 17):
    assert S.expand(equation(z**j*p, 2*j) - j*(g-j)*z**(j-1)*p) == 0
print("Comparison equation through degree 32")

# Independent polynomial check of the radial equation for the integer cases.
r, rho = S.symbols("r rho", positive=True)
for sign in [-1, 1]:
    for n in [0, 1, 2, 7]:
        for j in range(6):
            b = sign*n
            profile = z**j
            f = r**b * profile.subs(z, rho*r**2)
            radial = S.diff(r*S.diff(f, r), r) + (4*a*rho*r-n*n/r)*f
            ode = z*S.diff(profile, z, 2)+(1+b)*S.diff(profile, z)+a*profile
            assert S.expand(radial-4*rho*r**(b+1)*ode.subs(z, rho*r**2)) == 0
print("Radial energy equation verified for both signs")
