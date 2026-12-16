"""Finite geometry checks for opposites-with-large-residue.md."""
from cmath import exp, sqrt
from math import pi


def p(z):
    return 1-(z+1/z)/2


def misses(endpoint, test):
    u = test/endpoint
    return abs(u.imag)>1.e-8 or u.real < -1.e-8 or u.real > 1+1.e-8


def choose(h,j):
    # At most one of modulus one. Return target and other point.
    if max(abs(h), abs(j)) < 1-1.e-9:
        return min([(p(a*z),p(a*w)) for a in [-1,1] for z,w in [(h,j),(j,h)]],
                   key=lambda pair:abs(pair[0]))
    if abs(h) < abs(j):
        h,j = j,h
    if abs(h.imag) > 1.e-9:
        return p(h),p(j)
    sign = -1 if h.real > 0 else 1
    return p(sign*j),p(sign*h)


def main():
    total = 0
    for r in [.03,.5,.89,.999]:
        t = min(r/100,(1-r)/10)
        assert 1+(r/t+t/r)/2 < (1/t-t)/2-1
        for u in range(1,24):
            c = r*exp(1j*pi*u/12)
            for radius in [1., r, r**.5, .5*(1+r)]:
                for v in range(24):
                    h = radius*exp(1j*pi*v/12)
                    j = c/h
                    if abs(h-j)<1.e-9:
                        continue
                    target, other = choose(h,j)
                    assert misses(target, other)
                    assert misses(target, 2)
                    total += 1
            for sign in [-1,1]:
                h = sign*sqrt(c)
                assert p(h).imag*p(-h).imag < 0
                assert misses(p(h),p(-h))
                assert misses(p(h),2)
    assert p(.5)<0 and p(-.5)>2
    assert not misses(p(-.5),2)
    print(total, "isolated segments passed. Both neighboring signs and the real obstruction checked.")


if __name__ == "__main__":
    main()
