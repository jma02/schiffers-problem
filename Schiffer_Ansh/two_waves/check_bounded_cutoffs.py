"""Deterministic checks for bounded-energy-cutoffs-for-surrounding-obstacles.md."""
from math import cos, exp, log, pi, sin


def kernel(a, n, s):
    """One angular coefficient of the inverse, continuous at zero."""
    if n == 0:
        return max(s, 0.0) * exp(-a * max(s, 0.0))
    if n < a:
        if s <= 0:
            return 0.0
        return (exp(-(a - n) * s) - exp(-(a + n) * s)) / (2 * n)
    return -exp(-n * abs(s) - a * s) / (2 * n)


def check_modes():
    for m in (1, 3, 21, 128, 1024):
        a = m + 0.5
        for s in (-1.0, -0.03, 0, 0.001, 1 / a, 0.2, 3.0):
            terms = [kernel(a, n, s) for n in range(4 * m + 1)]
            assert all(0 <= g <= 1 / (2*a) for g in terms[:m+1])
            assert all(-1/(2*n) <= terms[n] <= 0 for n in range(m+1, len(terms)))
            # Include a majorant for both omitted tails in the square sum.
            assert a*(2*sum(g*g for g in terms) + 1/(8*m)) < 3
            for theta in (0.02, 0.5, 1.0, 2.4, pi):
                low = terms[0] + 2*sum(terms[n]*cos(n*theta) for n in range(1, m+1))
                assert abs(low) <= min(1.0000001, 3/(a*abs(sin(theta/2))))
        for n in (0, m, m+1, 4*m):
            for xi in (0, 0.5, 3, 30, 3000):
                # Transform the two one-sided exponential kernels separately.
                d = a + 1j*xi
                multiplier = 1 / (d*d - n*n)
                split = (1/(d-n) - 1/(d+n))/(2*n) if n else 1/(d*d)
                assert abs(split - multiplier) < 1e-12
                if n > a:
                    assert multiplier.real < 0
    print("Fourier inversion, high-mode sign and low-mode estimates passed")


def check_clusters():
    for n in (64, 256, 1024, 4096, 16384):
        cost = 0
        j = 1
        while 4**j <= n:
            L = 4**j
            T = 2**j*n
            assert T - L > log(100*n)
            cost += n/T
            # The logarithmic interaction of distinct centers after scaling by s_j.
            mean = sum(-log(2*sin(pi*h/n)) for h in range(1, n))/n
            assert abs(mean + log(n)/n) < 1e-11
            assert (T/n + (n-1)*L/n + mean) <= 2*L
            assert (L - L/4)/L == 0.75
            j += 1
        assert cost < 1
        print(f"{n:5} disks per ring, {j-1} rings, cover sum {cost:.7f}")


if __name__ == "__main__":
    check_modes()
    check_clusters()
