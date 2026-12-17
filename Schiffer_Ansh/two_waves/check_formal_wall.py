"""Checks for the common-wall proof. Requires mpmath and sympy."""
import mpmath as mp
import sympy as sp


def radial_test():
    # Compare the integral including transverse displacement with the
    # Hankel fundamental solution. Ratios remove the dimensional constant.
    mp.mp.dps = 32
    k = mp.mpf("1.3")
    R = 9
    errors = []
    for n in range(2, 8):
        lam = mp.mpf(n-1)/2
        nu = lam-mp.mpf("0.5")

        def value(a, b):
            def integrand(w):
                u = w*w
                z = 1+1j*u
                mean = mp.hyp0f1(lam, -k*k*(1-z*z)*b*b/4)
                return (2*w**(n-2)*(u-2j)**(lam-1)
                        *mp.exp(-k*(R+a)*u)*mean)
            return mp.exp(1j*k*(R+a))*mp.quad(integrand, [0, 1, 3, 5])

        def exact(a, b):
            r = mp.sqrt((R+a)**2+b*b)
            return mp.hankel1(nu, k*r)/r**nu

        scale = value(0, 0)/exact(0, 0)
        for a, b in [(1, 1), (-2, 2)]:
            errors.append(abs(value(a, b)/exact(a, b)/scale-1))
    print("Hankel ratio comparisons:", len(errors),
          "largest relative error:", mp.nstr(max(errors), 5))
    assert max(errors) < mp.mpf("1e-22")


def drift_test():
    s, t = sp.symbols("s t")
    count = 0
    for power in range(6):
        for odd in (0, 1):
            # Even and odd transverse data on the axis.
            p = s**power
            P = p*t**odd
            for j in range(odd, 2*power+odd, 2):
                p = -(sp.diff(p, s, 2)+2*sp.I*sp.diff(p, s))/((j+1)*(j+2))
                P += p*t**(j+2)
            assert sp.expand(sp.diff(P,s,2)+sp.diff(P,t,2)
                             +2*sp.I*sp.diff(P,s)) == 0
            poly = sp.Poly(P,s,t)
            d = poly.total_degree()
            assert [m for m in poly.monoms() if sum(m)==d] == [(0,d)]
            count += 1
    print("Drift polynomials checked:", count)


def reduction_test():
    T, Y, X, A, B = sp.symbols("T Y X A B")
    for m in range(1, 5):
        for n in range(1, 6):
            # At Y = X + T^2 H the two reductions are H^m and
            # (1+X)H^n, with different orders to be cleared.
            f = (Y-X)**m-T**(2*m)*A
            g = (1+X)*(Y-X)**n-T**(2*n)*B
            R = sp.Poly(sp.resultant(f,g,Y), T)
            Q = R.nth(min(q for (q,) in R.monoms()))
            assert Q != 0
            H = sp.Symbol("H")
            assert sp.expand(Q.subs({A:H**m, B:(1+X)*H**n})) == 0
    print("Nontrivial reduced relations:", 20)


if __name__ == "__main__":
    radial_test()
    drift_test()
    reduction_test()
