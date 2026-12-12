"""Check (10) in finite-dimensional-disk-data.md against the circular series.

Use k = radius = 1, c = 0, z = i*t, fixed opposite anchor 2.
At direction 1 this is the ray of maximum growth. All columns use
the SAME divisor. These finite truncations illustrate the limit only.
"""

import mpmath as mp


def hankel(x, count):
    a, b = mp.hankel1(0, x), mp.hankel1(1, x)
    yield a
    for n in range(1, count+1):
        yield b
        a, b = b, 2*n*b/x-a


def compare(t, coefficients, cut):
    z = mp.j*t
    radius = mp.sqrt(2*z)
    angle = z/radius
    directions = [mp.mpc(1), mp.exp(mp.j*mp.pi/3), mp.mpc(-1)]
    terms = [[], [], []]
    for n, h in enumerate(hankel(radius, len(coefficients)-1)):
        for d, column in zip(directions, terms):
            mode = angle/d
            factor = mode**n+mode**(-n) if n else 1
            column.append(coefficients[n]*h*factor)
    target = -mp.exp(mp.j*(z+1/z)/2)
    values = [mp.fsum(column)/target for column in terms]
    delta = max(abs(mp.fsum(col[cut:])/target) for col in terms)
    return abs(1-values[0]), abs(values[1]), abs(values[2]), delta


if __name__ == "__main__":
    mp.mp.dps = 95
    coeff = [-mp.j**n*mp.besselj(n, 1)/h
             for n, h in enumerate(hankel(mp.mpf(1), 480))]
    print("t    target_error    60_degrees    opposite    change_from_360_to_480")
    previous = mp.inf
    for s in ("0.04", "0.02", "0.01", "0.005"):
        row = compare(mp.mpf(s), coeff, 361)
        print(s, *(mp.nstr(v, 9) for v in row))
        assert row[0] < previous and row[3] < mp.mpf("1e-50")
        previous = row[0]
    assert row[0] < mp.mpf("0.01") and max(row[1:3]) < mp.mpf("1e-19")
