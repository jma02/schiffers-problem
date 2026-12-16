"""Finite algebra checks for smallest-resolved-disk.md. Standard library."""
from math import exp, log, pi, sin
from cmath import exp as cexp


def envelope():
    # The maximizing depths decrease, with changes of active index.
    lines = [(-5.0, 0.09), (-7.0, 0.043), (-13.0, 0.013), (-25.0, 0)]
    B = [max((y-d*l, -d) for y, d in lines) for l in range(1001)]
    assert len(set(t[1] for t in B)) == 4
    assert all(u[1] <= v[1] for u, v in zip(B, B[1:]))
    for y, d in lines:
        a = [exp(y-d*l-B[l][0]) for l in range(len(B))]
        assert max(a) <= 1+1e-12
        assert sum(abs(x-y) for x, y in zip(a, a[1:])) <= 2+1e-12
    A = [B[0][0]-t[0] for t in B]
    for l in range(len(B)):
        for j in range(l+1):
            assert A[l] <= A[j]+A[l-j]+1e-12
    print("four active depths, variation and submultiplicativity checked")


def triangular_sum():
    for J in (16, 147, 1000):
        for u in (-0.25, 0., 0.4):
            for angle in (1.5/J, 5.7/J, 0.17, 2.91):
                z = cexp(u/J-1j*angle)
                direct = sum((1-abs(p)/J)*z**p for p in range(1-J, J))
                factored = (1-z**J)*(1-z**(-J))/(J*(1-z)*(1-1/z))
                assert abs(direct-factored) < J*1e-11
    print("two-sided triangular sum checked at unequal depths")


def isolation(N):
    # Two nearby depths and one separated layer. Exponents use the
    # reference line to avoid underflow with very small common weights.
    J = 18*N
    k = 4*J
    nodes = [(2*pi*i/N+0.09*sin(5*i)/N,
              0.002*(i % 2)/N, -3*log(N)+0.04*sin(4*i))
             for i in range(N)]
    nodes += [(2*pi*i/N, 0.17/N, -2*log(N)) for i in range(N)]
    theta, depth, mass = max(nodes, key=lambda v: v[2]-k*v[1])
    assert depth == 0
    value = 0j
    for p in range(1-J, J):
        n = p+k
        value += (1-abs(p)/J)*sum(cexp(m-mass-(d-depth)*n-1j*n*(s-theta))
                                   for s, d, m in nodes)
    print("N", N, "isolated sum / J", round(abs(value)/J, 9))
    assert abs(value-J) < J/2


if __name__ == "__main__":
    envelope()
    triangular_sum()
    for n in (24, 47, 96):
        isolation(n)
