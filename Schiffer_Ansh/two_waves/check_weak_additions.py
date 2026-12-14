"""Interval checks of the scales used for weak additions. Requires python-flint.

Use the certified circular box. Set the unspecified exponential constants
in gamma and H to zero for this test only. These finite checks give no
threshold for the nonlinear theorem.
"""
from flint import arb
from check_center_value import b, H


def check(M, divisor):
    N = M + 1
    m = M//divisor
    r0 = b+2
    gamma = arb(M)**(-M)
    upper = arb(M)**(-M-m)
    j = abs(b.bessel_j(N))
    response = j/abs(H(N, b))
    # Source perturbation at fixed radius divided by the incident mode.
    ratios = [upper/abs(b.bessel_j(s)) for s in (N, N+19, N+21)]
    contamination = upper*gamma/response
    assert all(0 < r < arb("1e-50") for r in ratios)
    assert 0 < contamination < arb("1e-50")
    # Compare the high-mode Hankel penalty to M^(-beta M) up to exp(C M).
    # A lower endpoint m-22 suffices for this test.
    shift = m-22
    cost = (arb(M)**m/abs(H(shift, r0))).log()/M
    assert abs(cost) < 7
    gaps = [r.log()/arb(10).log() for r in ratios]
    print("M", M, "beta=1/"+str(divisor),
          "worst log10 input ratio", max(gaps),
          "log10 far ratio", contamination.log()/arb(10).log(),
          "Hankel log cost/M", cost)


if __name__ == "__main__":
    for M in (256, 512, 1024):
        for divisor in (1, 2):
            check(M, divisor)
