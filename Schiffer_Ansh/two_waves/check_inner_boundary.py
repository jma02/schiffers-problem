"""Local checks for inner-boundary-without-growth-bounds.md. Requires mpmath.

These test identities on analytic model functions, without a scattering
condition. The parameter segment for (14) and (18) crosses a critical point.
"""

import mpmath as mp

mp.mp.dps = 50
i = mp.j
s1, s2 = mp.mpf(-2), mp.mpf("1.25")


def H(z):
    return z*z + z


def check_area():
    # Y(w) = w^n, w positive. Lift a broken translation and differentiate
    # the lift in the start and arclength, as in (12).
    for n in (2, 3, 7):
        for w in (mp.mpf("0.8"), mp.mpf("1.2")):
            for l in (mp.mpf("0.5"), mp.mpf(2)):
                def v(a, t):
                    shift = t if t < 1 else 1 + (t-1)*i
                    return (a**n + shift)**(1/mp.mpf(n))

                start = mp.diff(lambda a: v(a, l), w)
                speed = abs(mp.diff(lambda t: v(w, t), l))
                assert abs(start - (w/v(w, l))**(n-1)) < mp.mpf("1e-44")
                assert abs(speed*n*abs(v(w,l))**(n-1)-1) < mp.mpf("1e-44")
    print("Verified the translated inverse derivatives at 12 points.")


def check_integral():
    # p = 1, V_zw = -H'(z)Y'(w)V. No zero data are needed for (14).
    D = H(s2) - H(s1)
    M = mp.mpf("2.4")
    N = mp.sqrt(abs(D)*M)
    b = 1 + 0.25*i
    w_end = mp.mpf("0.4") + 0.2*i
    x = lambda z: (H(z)-H(s1))/D
    y = lambda w: D/abs(D)*(w+w*w)/M
    V = lambda z,w: mp.exp(b*H(z)-(w+w*w)/b)

    def horizontal(w, a):
        return mp.quad(lambda z: mp.exp(-N*a*x(z))*b*(2*z+1)*V(z,w),
                       [s1, -0.5, s2])

    errors = []
    for a in (1+i, -1+i, -1-i, 1-i):
        def vertical(z):
            return N/a * mp.quad(
                lambda w: mp.exp(N*y(w)/a)*V(z,w)*D/abs(D)*(1+2*w)/M,
                [0, w_end])

        rhs = (vertical(s1) - mp.exp(-N*a)*vertical(s2)
               + mp.exp(N*y(w_end)/a)*horizontal(w_end,a))
        errors.append(abs(horizontal(0,a)-rhs))
    print("Largest residual in (14)", mp.nstr(max(errors), 5))
    assert max(errors) < mp.mpf("1e-40")


def check_subtraction():
    # Here f is nonzero at the turning point. Its pushforward is not
    # a single-valued analytic density near that point.
    Z = 10+2*i
    integral = lambda a,b: mp.quad(lambda z: mp.exp(z)/(H(z)-Z), [a,b])
    for h in (i/10, i/50, i/100):
        diff = integral(s1+h,s2+h)-integral(s1,s2)
        ends = integral(s2,s2+h)-integral(s1,s1+h)
        assert abs(diff-ends) < mp.mpf("1e-42")
    print("Verified (18) on three pairs of paths.")


if __name__ == "__main__":
    check_area()
    check_integral()
    check_subtraction()
