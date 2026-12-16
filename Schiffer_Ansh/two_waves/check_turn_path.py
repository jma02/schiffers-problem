"""Check constants of the projection and trace argument for simple poles."""
from fractions import Fraction as F
from cmath import sqrt, exp
from math import pi, cos, log


def rectangles():
    cases = 0
    for q in [F(j, 200) for j in range(1, 101)] + [F(1, 10000)]:
        # Scale R to one. The limiting range is q <= H/R <= 1/2.
        for h in [q, (q+F(1, 2))/2, F(1, 2)]:
            length = 1-F(3, 2)*h
            assert length >= F(1, 4)
            assert (1+q/4)*length < 1-h
            assert h-q*(1-h) >= q*q
            assert 1-(1+q/32)*length > F(7, 5)*h
            assert 1+q/16 < (1-q/16)*(1+q/4)
            # Connectors at s in [ell, (1+q/32)ell] are common
            # to rectangles for ell and 2ell.
            assert F(2, 3) < 1 < 1+q/32 < 2*(1+q/32)
            assert (1+q/32)/2 > F(1, 3)
            # Any error in the slope and tube radius below q/100
            # still leaves a loss of at least q*s/2.
            assert (1+q/4)*2*q/100 < q/6
            assert (pi/float(q)+10) < 50*(1+1/float(q))
            cases += 1
    return cases


def side_barrier():
    count = 0
    for eps in (0.01, 1e-6, 1e-12):
        for dr in (1.0, 0.7, 0.1, 1e-8):
            delta = eps**0.5
            b = 2*eps*dr   # scaled to d=1
            for j in range(512):
                f = 0.5*delta*exp(2j*pi*j/512)
                if f.real <= b/2:
                    assert 3*sqrt(b-f).real/delta**0.5 >= 1
                    count += 1
    for m in (0.1, 0.5, 1, 2):
        # Midpoints undercount the centered integral of log(2/|x|).
        val = sum(log(4/m)-log((j+0.5)/1000) for j in range(1000))/1000
        assert 0 < 1+log(4/m)-val < 0.001
    return count


def scales():
    for q in (0.001, 0.01, 0.13, 0.25, 0.49, 0.5):
        assert cos(q*2*pi) < 1
        assert 0 < q*(2*pi+0.1) < 2*pi
        assert cos(q*0.1) < 1
        # Log of R*T*exp(-1.4H) with H=qR.
        costs = [log(h/q)-0.4*h for h in (100, 1000, 10000)]
        assert costs[2] < costs[1] < costs[0] < 0
        assert max(0.75, 0.5, 0.25) < 1


if __name__ == "__main__":
    print(rectangles(), "rectangle and scale tests")
    print(side_barrier(), "square-root barrier checks")
    scales()
    print("Turn gaps and vertical integral scales passed")
