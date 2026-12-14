"""Sample interval checks of the growing-disk estimates. Requires python-flint."""
from flint import arb, ctx

ctx.prec = 2400


def bessel_bound(n):
    fact = arb.fac_ui(n)
    for divisor in (2, 3, 8, 32):
        s = arb(n)/divisor
        value = s.bessel_j(n)
        scale = (s/2)**n/fact
        assert scale*(-s*s/(2*n)).exp() < value < scale
        w = n-s*s.bessel_j(n+1)/value
        assert w > n-s*s/n


def weighted_omission(M):
    # Check the growth rate using one fixed b and alpha. These do not
    # specify the constants required by the asymptotic theorem.
    b, alpha = arb("26.19757560789544"), arb("0.001")
    n = M+1
    L = (alpha*M)**(M+21)*b.bessel_j(n)
    rate = L.log()/M
    limit = (arb(1).exp()*b*alpha/2).log()
    assert abs(rate-limit) < 200/M
    q = 60*alpha
    assert q**(2*M) < L
    print("M", M, "log rate", rate, "limit", limit)


if __name__ == "__main__":
    for n in (1, 2, 5, 21, 32, 63, 128, 512, 1024):
        bessel_bound(n)
    ctx.prec = 96
    print("All 36 regular radial comparisons passed.")
    for M in (256, 512, 1024, 2048):
        weighted_omission(M)
