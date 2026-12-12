"""Check the real-rank calculation in one-equal-amplitude-measurement.md.

The disk has radius and wavenumber one. The exact partial-wave series is
truncated at two different orders. These are checks, not the proof.
Requires mpmath.
"""
import mpmath as mp

mp.mp.dps = 38
point = (mp.mpf("1.7"), mp.mpf("0.62"))
radius = mp.hypot(*point)
phi = mp.atan2(point[1], point[0])


def plane(alpha):
    d = (mp.cos(alpha), mp.sin(alpha))
    u = mp.exp(1j * sum(x * y for x, y in zip(point, d)))
    return u, 1j * d[0] * u, 1j * d[1] * u


def modes(N):
    # Combine the two equal Hankel orders in the plane-wave expansion.
    out = []
    for m in range(N + 1):
        coef = -(2 if m else 1) * 1j**m * mp.besselj(m, 1) / mp.hankel1(m, 1)
        h = mp.hankel1(m, radius)
        dh = m * h / radius - mp.hankel1(m + 1, radius)
        out.append((coef * h, coef * dh))
    return out


def total(alpha, series):
    u, ux, uy = plane(alpha)
    dr = dt = 0
    for m, (h, dh) in enumerate(series):
        a = m * (phi - alpha)
        u += h * mp.cos(a)
        dr += dh * mp.cos(a)
        dt -= m * h * mp.sin(a) / radius
    return (u, ux + mp.cos(phi)*dr - mp.sin(phi)*dt,
            uy + mp.sin(phi)*dr + mp.cos(phi)*dt)


def rank_test(f, g):
    a = g[0]*f[1] - f[0]*g[1]
    b = g[0]*f[2] - f[0]*g[2]
    return abs(a*b.conjugate() - b*a.conjugate())


if __name__ == "__main__":
    long = modes(27)
    for alpha in (mp.pi, mp.pi / 2, mp.mpf("0.01")):
        free = rank_test(plane(0), plane(alpha))
        assert free < mp.mpf("1e-35")
        a, b = (rank_test(total(0, long[:size]), total(alpha, long[:size]))
                for size in (17, 28))
        print("angle", mp.nstr(alpha, 9), "free", mp.nstr(free, 5),
              "disk", mp.nstr(b, 15), "change", mp.nstr(abs(a-b), 5))
        assert b > mp.mpf("1e-12") and abs(a-b) < mp.mpf("1e-15")
