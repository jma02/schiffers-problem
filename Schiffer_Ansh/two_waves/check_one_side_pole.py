"""Exact inequalities and reflection labels from one-side-of-a-reachable-pole.md."""
from fractions import Fraction as F


def check_orders():
    count = 0
    for d in range(1, 51):
        for e in range(201):
            m = max(2*d, d+e)
            beta = F(m, 2)-F(1, 4)
            assert F(m-1, 2) < beta
            assert e < m
            if e < d:
                assert F(d+e, 2) < beta < d
            else:
                gamma = beta / e
                assert F(1, 2) < gamma < 1
                if e > d:
                    assert gamma/(1-gamma) < F(e+d, e-d)
            count += 1
    print(count, "order pairs checked")


def check_example():
    a = F(1, 2)
    p = F(10)
    marks = {p, F(1, 10), F(1, 40)}
    assert {1/p, a*a/p} == marks - {p}
    # All further labels escape the set, since neither 10/0.1 nor
    # 10/0.025 is a power of four. Check each geometric progression.
    for z in marks:
        assert (z in {p} or 4**3 < p/z < 4**4 or 4**4 < p/z < 4**5)
    assert p**2/F(1101, 100)**2 > F(4, 5)
    terms = [(F(1), F(899, 100), 2), (F(1, 10), F(39, 100), 1),
             (F(1, 40), F(465, 1000), 1)]
    bound = F(0)
    for coeff, dist, n in terms:
        assert F(n+1, n)*coeff/dist < 1
        bound += n*coeff**n/dist**(n+1)
    assert bound/10000 < F(1, 1000)
    print("Uniform perturbation bound", float(bound/10000))


if __name__ == "__main__":
    check_orders()
    check_example()
