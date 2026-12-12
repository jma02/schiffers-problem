"""Check the linear comparison at the first omitted negative order.

Uses python-flint. Importing check_center_value certifies the reference
crossing box. These finite checks concern the circle linearization only.
"""
from flint import arb
from check_center_value import a, b, slope, H, inverse


def test(M):
    N = M + 1
    ell = N + 20
    orders = [ell + 1, 1 - ell, -N]
    assert orders == [M + 22, -(M + 20), -(M + 1)]
    assert all(M < abs(m) <= 2*M for m in orders)

    def row(label, m):
        n = abs(m)
        d = H(n, b)/H(n, a)
        if m < 0:
            d = d.conjugate()
        # Rows act on h_b[ell] and (a/b)^ell h_a[ell]. The last
        # equation is conjugated too, which leaves absolute values fixed.
        return ([slope(label, b), -d*(b/a)**ell*slope(label, a)],
                b.bessel_j(n) - d*a.bessel_j(n))

    first = [row(1, m) for m in orders[:2]]
    last, multiplier = row(20, -N)
    inv = inverse([r for r, _ in first])
    response = [sum(x*y for x, y in zip(last, col)) for col in zip(*inv)]
    # Bound both first coefficients by 3/2 and the last from below by 1/2.
    wall = sum(abs(x*entry[1]) for x, entry in zip(response, first))
    relative = 3*wall/abs(multiplier)
    assert relative < arb("1e-6")
    scale = abs(multiplier/H(N, b))
    scaled_log = (-scale.log()/(M*arb(M).log()))
    print("M", M, "relative wall bound", relative, "log exponent", scaled_log)
    assert 0 < scaled_log < 2


if __name__ == "__main__":
    for cutoff in (64, 128, 256, 512, 1024):
        test(cutoff)
