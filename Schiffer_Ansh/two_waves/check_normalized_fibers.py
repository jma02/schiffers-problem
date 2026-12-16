"""Examples of the identities in the normalized projection argument."""
from cmath import exp
from math import log, pi


def green(v, w):
    return -log(abs((v-w)/(1-w.conjugate()*v)))


for n in range(1, 14):
    for z in [.17+.23j, -.42j, .79-.43j]:
        for w in [-.27j, .65+.22j]:
            ys = [w**(1/n)*exp(2j*pi*j/n) for j in range(n)]
            total = sum(green(z, y) for y in ys)
            assert abs(total-green(z**n, w)) < 1e-12
            for m in range(1, 7):
                grouped = sum(green(z**m, y**m) for y in ys)
                assert total <= grouped+1e-12
    e = [1]
    for k in range(n):
        q = exp(1j*(k*k+1)/7)
        e = [a+q*b for a, b in zip(e+[0], [0]+e)]
    assert max(abs(e[j]-e[-1]*e[n-j].conjugate()) for j in range(n+1)) < 1e-10

for delta in [.1, .32, .9]:
    for j in [2, 6, 10, 14]:
        r = 1-2**(-j)
        v = 1-delta+delta*r
        assert abs((1-r)*(1+v)/(1-v)-(2/delta-(1-r))) < 1e-8
print("Green comparisons, boundary symmetric functions and tangent disk checks passed.")
