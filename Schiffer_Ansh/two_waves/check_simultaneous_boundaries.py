"""Check (9) in simultaneous-boundaries-of-the-gap.md. Requires mpmath."""
import mpmath as mp

mp.mp.dps = 50
w0 = mp.mpf("0.31")
Y = lambda w: w + w**2
yp = 1 + 2*w0


def check(length, modes, proportional):
    # X = length - Y, Z = -Y, so both horizontal endpoints move.
    slopes = []
    errors = []
    for k, b in modes:
        assert abs(k*k + b*b - 1) < mp.mpf("1e-45")

        def U(t, w):
            return mp.exp(b * (t - 2*Y(w))) * mp.sin(k*t)

        def M(w):
            return mp.quad(lambda t: U(t, w), [0, length])

        N = mp.quad(lambda t: (length-t)*U(t, w0), [0, length])
        d0, d1 = (mp.diff(lambda t: U(t, w0), end) for end in (0, length))
        slopes.append(d1/d0)
        errors += [abs(U(length, w0)), abs(-yp*d1 + yp*d0 - yp*M(w0)),
                   abs(mp.diff(M, w0) - length*yp*d0 + yp*N)]
        if proportional:
            errors += [abs(M(w0)), abs(N-length*d0)]

    if proportional:
        assert abs(slopes[1]-slopes[0]) < mp.mpf("1e-40")
    else:
        assert abs(slopes[1]-slopes[0]) > 1
    assert max(errors) < mp.mpf("1e-40")
    print("proportional" if proportional else "independent",
          "largest residual", mp.nstr(max(errors), 5))


check(2*mp.pi, [(mp.mpf("0.5"), mp.sqrt(3)/2), (1, 0)], False)
check(4*mp.pi, [(mp.mpf("1.25"), 0.75j), (1, 0)], True)
