"""Test the bent path identity and the dilation estimate for signed masses."""
import mpmath as mp
from fractions import Fraction as F


def check_lift():
    mp.mp.dps = 45
    w = 3 + 2*mp.j
    u = 1 - mp.j
    B = mp.mpf(3)/5
    eta = mp.mpf("1.6")

    def integrand(t):
        q = u/(w*mp.exp(t))
        # Kernel for g_N, with m=-1. Use an exact hypergeometric expression.
        kernel = -B*mp.hyp0f1(2, -B*(1-mp.exp(-t)))
        return kernel*q**21/(1-q)

    a = mp.quad(integrand, [0, eta])
    bent = [0, -mp.mpf(".15")+mp.j/5, mp.mpf(".6")+mp.j/3,
            mp.mpf("1.1")-mp.j/4, eta]
    b = mp.quad(integrand, bent)
    relative = abs((a-b)/a)
    assert relative < mp.mpf("1e-32")
    print("Bent path relative error", mp.nstr(relative, 5))


def check_dilations():
    # An atomic measure on a radial chain, with the scaled copy shifted one
    # step toward the exit. Weight e^(h*s) becomes an exact geometric weight.
    for v in [[1]*18, [3, -1, 4, -1, 5, 9, 2], [1, 0, 0, 1, 1]]:
        n = len(v)
        diff = [a-b for a, b in zip(v+[0], [0]+v)]
        for base in [F(1), F(11, 10), F(7)]:
            weights = [base**(n-i) for i in range(n+1)]
            norm = lambda data: sum(abs(a)*b for a, b in zip(data, weights))
            assert norm(v) + norm([0]+v) <= 2*n*norm(diff)
            assert [sum(diff[:j+1]) for j in range(n)] == v
    print("Weighted cancellation and exact recovery on nine chains passed.")


if __name__ == "__main__":
    check_lift()
    check_dilations()
