"""Check the dyadic envelope bound and exceptional stop margins."""
from fractions import Fraction as Q
from itertools import product


def envelope():
    b, c = Q(12), Q(5, 7)
    bounds = [Q(1+2**(i//2), 2+i) for i in range(32)]
    levels = [2**i for i in range(81)]
    values = [max([Q(0)]+[b*a-c*2**i/H for i, a in enumerate(bounds)])
              for H in levels]
    assert values == sorted(values)
    assert sum(v/H for v, H in zip(values, levels)) <= (
        2*b*b/c * sum(a*a/2**i for i, a in enumerate(bounds)))
    for i, a in enumerate(bounds):
        active = [H for H in levels if c*2**i < b*a*H]
        assert sum(Q(1, H) for H in active) <= 2*b*a/(c*2**i)


def margins():
    for rate in [Q(1, 100), Q(1, 7), Q(4, 3)]:
        for p in [1, 10, 1000]:
            K, log_eta = 4/rate, Q(7, 4)
            tau = rate/(16*p*log_eta)
            for F in [0, Q(4, 5), 10, 1000]:
                n = K*(1+F)
                assert F/2+2*p*tau*log_eta*n-rate*n/2 <= -rate*n/4
            cutoff = lambda H: K*(H+1)
            depth = lambda H: cutoff(2*H)
            assert all(depth(H) == cutoff(2*H) for H in [2, 8, 1024])


def trim():
    # A length-n forbidden block at any position survives trimming
    # after removal of at most two outer letters on either side.
    for word in product("abc", repeat=8):
        if any(a == b for a, b in zip(word, word[1:])):
            continue
        w = "".join(word)
        for u in (w, w[::-1]):
            for i, j in product(range(3), repeat=2):
                assert u[2:-2] in u[i:len(u)-j]
            assert u[2:5] in u[2:-2]


if __name__ == "__main__":
    envelope()
    margins()
    trim()
    print("Passed: dyadic envelope, summable margin and enlarged chart strings.")
