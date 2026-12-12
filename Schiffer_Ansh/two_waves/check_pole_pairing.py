"""Check the conserved pairing for two resonant Bessel profiles."""

import mpmath as mp

mp.mp.dps = 50


def check(n, first, last):
    b = mp.besseljzero(n, last)
    lam = (mp.besseljzero(n, first)/b)**2

    def positive(x):
        return x**(-mp.mpf(n)/2)*mp.besselj(n, b*mp.sqrt(x))

    def negative(x):
        return x**(mp.mpf(n)/2)*mp.besselj(n, b*mp.sqrt(x))

    def direct(x):
        return (mp.diff(positive, x)*negative(x)
                - positive(x)*mp.diff(negative, x))

    def reduced(x):
        return -n*mp.besselj(n, b*mp.sqrt(x))**2/x

    a = mp.quad(direct, [lam, 1])
    c = mp.quad(reduced, [lam, 1])
    err = max(abs(a-c), *(abs(f(x)) for x in (lam, 1)
                           for f in (positive, negative)))
    print(n, first, last, mp.nstr(lam, 10), mp.nstr(a, 12), mp.nstr(err, 5))
    assert err < mp.mpf("1e-44") and a < 0


if __name__ == "__main__":
    print("order first last lambda pairing max_error")
    for case in [(1, 1, 2), (2, 2, 4), (5, 1, 3), (8, 1, 2)]:
        check(*case)
