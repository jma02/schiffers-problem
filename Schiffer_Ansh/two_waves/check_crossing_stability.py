"""Elementary checks for stability-at-crossings.md."""
from math import pi, sin, cos, log, sqrt


def rank_two_columns(u, v):
    # Integer data in real coordinates of complex observations.
    if not any(u + v):
        return 0
    return 2 if any(a*d != b*c for a,b in zip(u,v)
                    for c,d in zip(u,v)) else 1


def rank_test():
    for f,g,rank in [([0j,0j],[0j,0j],0),
                     ([2+3j,1j],[2+3j,1j],1),
                     ([1j,0j],[1+0j,0j],1),
                     ([2+3j,1j],[2+3j,-1j],2),
                     ([1j,1+0j],[0j,0j],2)]:
        def project(c):
            return [c*a-c.conjugate()*b for a,b in zip(f,g)]

        def coords(c):
            return [x for z in project(c) for x in (z.real,z.imag)]

        u,v = coords(1+0j), coords(1j)
        assert coords(3-2j) == [3*a-2*b for a,b in zip(u,v)]
        assert rank_two_columns(u,v) == rank


def cap():
    # Unit disk, xi=1, identity map. At radius r the length of
    # the image crosscut is at most pi*r.
    for power in range(1,60):
        delta = 2.**(-power)
        r = delta**0.75
        assert delta < r < sqrt(delta)
        assert pi*r < 2*pi/sqrt(abs(log(delta)))


def perturbations():
    # Simple radial graphs converging uniformly to a circle.
    for n in (4, 12, 32, 128):
        def radius(t):
            return 1+sin(n*n*t)/n

        def derivative(t):
            return n*cos(n*n*t)

        assert derivative(0) == n
        for j in range(128):
            t = 2*pi*j/128
            assert radius(t)>0 and abs(radius(t)-1) <= 1/n+1e-14


if __name__ == "__main__":
    rank_test()
    cap()
    perturbations()
    print("Rank, cap and unbounded derivative checks passed.")
