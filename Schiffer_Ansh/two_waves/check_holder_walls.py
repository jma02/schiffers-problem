"""Exact local checks for holder-walls-and-two-derivatives.md. Requires SymPy."""

from fractions import Fraction as Q
from math import ceil
from sympy import I, diff, expand, integrate, symbols


def zero(expr):
    assert expand(expr) == 0


def endpoint_checks():
    t, v, z, w, u, b, p = symbols("t v z w u b p")
    # A varied analytic kernel with the required diagonal value.
    B = z + b + z**2
    K = p * (B - w) + (z - u) * (w**2 + u)
    H = 3 * u**3 + 2 * u**5
    W = H.subs(u, z) + integrate(K * H, (u, 0, z))
    # The first-derivative contributions cancel before estimating the error.
    zero(diff(W, z).subs(w, B) - diff(W, z).subs(w, -z)
         - (K.subs({u: z, w: B}) - K.subs({u: z, w: -z})) * H.subs(u, z)
         - integrate((diff(K, z).subs(w, B) - diff(K, z).subs(w, -z)) * H,
                     (u, 0, z)))
    Z = t + I*t**2
    Zstar = t - I*t**2
    c = (2 - I)*t + t**2
    cZ = c.subs(t, Z)
    kernel = K.subs({z: Z, w: Zstar, u: Z.subs(t, v)}) * diff(Z, t).subs(t, v)
    M = (cZ.subs(t, v) - cZ) * kernel
    zero(M.subs(v, t))
    diagonal = diff(M, t).subs(v, t)
    zero(diagonal + diff(c, t).subs(t, Z)*diff(Z, t)**2*p*(B.subs(z, Z)-Zstar))
    zero(diagonal.subs(t, 0) + (2-I)*p*b)
    F = (1+I)*t**4 - t**6
    N = t**8
    r = 2*t + t**2
    H2 = cZ*F + N

    def op(f):
        return integrate(expand(kernel * f.subs(t, v)), (v, 0, t))

    leading = integrate(expand(M * F.subs(t, v)), (v, 0, t))
    zero(H2 + op(H2) - r*(F+op(F)) - leading - (cZ-r)*(F+op(F)) - N - op(N))
    zero(diff(leading, t, 2) - diagonal*F
         - integrate(expand(diff(M, t, 2)*F.subs(t, v)), (v, 0, t)))


def exponents():
    count = 0
    for j in range(1, 20):
        alpha = Q(j, 20)
        s = 2 + alpha
        for _ in range(100):
            m = ceil(s)
            d = (s + alpha)/2
            assert (s-alpha)/2 >= 1
            assert min(m + alpha, m-1 + d, m-2 + s) >= s+alpha
            assert min(2*s, m+s, s+2) == s+2
            assert s+alpha < m+1
            mu = s + alpha/2
            if mu == ceil(mu):
                mu += alpha/10
            assert s + alpha/3 < mu < s + 2*alpha/3
            assert mu != ceil(mu) and mu < m+1
            s = mu
            count += 1
    return count


def derivative_check():
    # h(t)=t^n, |t|<=R. The maximal average towards zero equals |t|^n.
    count = 0
    for n in range(3, 42):
        for scale in (Q(1), Q(1, 2), Q(1, 10)):
            # After division by R^(2n-2).
            lhs = n*n * scale**(2*n-2)
            rhs = n*(n-1) * scale**n
            assert lhs <= 2*rhs
            count += 1
    return count


if __name__ == "__main__":
    endpoint_checks()
    print("Endpoint and trace identities verified.")
    print(exponents(), "exponent steps and", derivative_check(), "derivative cases passed.")
