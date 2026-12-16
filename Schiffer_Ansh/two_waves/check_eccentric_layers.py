"""Examples for eccentric-thin-layers.md. Requires mpmath."""
import mpmath as mp


def check_ray(c):
    # alpha = 0, z = -2 i x / c.
    H = [mp.hankel1(0, c), mp.hankel1(1, c)]
    for n in range(1, 540):
        H.append(2*n*H[-1]/c-H[-2])
    # An exact four-cycle avoids phase errors in machine complex
    # exponentiation getting amplified by the alternating sum.
    g = [-2j*(1,1j,-1,-1j)[n % 4]/(mp.pi*c*h) for n, h in enumerate(H)]
    values = []
    for x in (32, 64, 128):
        z = -2j*x/c
        weights = [1]+[z**n+z**(-n) for n in range(1, len(g))]
        forward = mp.fsum(v*w for v, w in zip(g, weights))
        opposite = mp.fsum(mp.conj(v)*w for v, w in zip(g, weights))
        ratio = abs(forward)/((2/c)*x*mp.exp(x))
        other = mp.log(max(1, abs(opposite)))/x
        values.append((ratio, other))
        assert abs(ratio-1) < mp.mpf("0.4") and other < mp.mpf("0.5")
    return values


def jump():
    # One turn of S changes sqrt(S) by a half-turn through the
    # upper half-plane, and multiplies the angular factor by (-1)^m.
    for n in (0, 1, 4, 20):
        r = mp.mpf("3.27")
        delta = (-1)**n*mp.bessely(n, -r)-mp.bessely(n, r)
        assert abs(delta-2j*mp.besselj(n, r)) < mp.mpf("1e-90")


if __name__ == "__main__":
    mp.mp.dps = 120
    jump()
    print("radius x forward_ratio opposite_log_rate")
    for c in (4, 6):
        first = check_ray(mp.mpf(c))
        with mp.workdps(180):
            second = check_ray(mp.mpf(c))
        for x, v, w in zip((32, 64, 128), first, second):
            assert max(abs(a-b) for a, b in zip(v, w)) < mp.mpf("1e-50")
            print(c, x, mp.nstr(v[0], 8), mp.nstr(v[1], 8))
