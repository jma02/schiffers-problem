"""Checks for physical-order-one-at-fractional-contacts.md. Requires SymPy."""
import sympy as sp
from math import gcd


def algebra():
    H, h, r, A, beta, m, K, v1, u, p, b = sp.symbols(
        "H h r A beta m K v1 u p b", nonzero=True)
    ratio = (1/(beta*m+1)-1/(m+1))/m
    assert sp.simplify(ratio - (1-beta)/((beta*m+1)*(m+1))) == 0
    L = (m*K**2 - m*(m-1)*K**2/2)/m
    assert sp.simplify(L - (3-m)*K**2/2) == 0
    assert sp.solve(beta**2 - (-beta/A)*A**2, A) == [-beta]
    # First primitive at each of the first two fractional powers.
    def coeff(power, k):
        return sp.expand_func(sp.binomial(power/h, k))*h**k
    def rhs(k):
        return u*coeff(H+1, k) - p*b*(1+k*r)*coeff(1, k)/(H+1+k*r)
    u0 = sp.solve(rhs(1)-H*v1/beta, u)[0]
    left = 2*beta/H*rhs(2).subs(u, u0) - (H+1-h)*v1
    curve = (h-1)/(H+1+2*r) - (h+r)/(H+1+r)
    assert sp.cancel(left + p*b*beta*curve) == 0
    assert sp.diff(curve, H, 2).expand() == (
        2*(h-1)/(H+1+2*r)**3 - 2*(h+r)/(H+1+r)**3).expand()
    print("Transport identity checked. Second derivative:", sp.diff(curve, H, 2))


def shifts():
    count = 0
    for h in range(1, 20):
        for e in range(1, h+2):
            s = min(e, h)
            N = 4 if (h, e) == (1, 2) else 3
            assert 2*s >= e and (N-1)*s > e
            # Any product of at least two nonordinary factors has
            # greater shift at each of the two powers used in the ratio.
            def least(k):
                return s if k == 1 else e
            for k in (N-1, N):
                assert all(least(j)+least(k-j) > e for j in range(1, k))
            for Q in range(N+1, 17):
                for R in range(Q+1, 3*Q):
                    if gcd(R, Q) != 1:
                        continue
                    assert len({(k*R) % Q for k in range(N+1)}) == N+1
                    assert 2*R+Q < 3*R
                    count += 1
    print("Shift cases:", count)


if __name__ == "__main__":
    algebra()
    shifts()
