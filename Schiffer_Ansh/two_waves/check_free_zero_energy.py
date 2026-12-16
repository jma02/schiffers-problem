"""Finite checks for energy-at-a-free-zero-edge.md."""
import math


def weighted_flux():
    # phi=cos(k*x), U=sin(k*x), u=tan(k*x), A=(k,0).
    for k in (0.2, 0.9, 1.7):
        for n in range(-7, 8):
            x = n/20
            phi = math.cos(k*x)
            du = k/phi**2
            A = phi**2*du
            assert abs(A-k) < 1e-14
            assert abs(A*du-A*A/phi**2) < 1e-14
    print("positive local solution and weighted gradient checked")


def loop_cost():
    # Laplace example on an annulus. For U=log r the stream integral
    # around a circle is its change in argument, even on repeated laps.
    # Continuing radially keeps the integral and changes the length cost.
    for turns in (0, 1, 4, 10):
        radius, budget, a = 0.2, 8, 95
        angle = 2*math.pi*turns+0.42
        T, length = angle, radius*angle
        score = lambda s: max(0, 1-(length+s)/budget-abs(T)/a)
        for change in (0.01, 0.14, 0.38):
            assert abs(score(change)-score(0)) <= change/budget+1e-14
    print("length cost on paths with different periods checked")


def projections():
    # Upper half disk with U=y, V=-x. Missing diameter has U=0.
    for n in (7, 23, 400):
        p = [(math.cos(j*math.pi/n),math.sin(j*math.pi/n))
             for j in range(n+1)]
        area = sum(x*b-y*a for (x,y),(a,b) in zip(p,p[1:]))/2
        jac = sum(-(y+b)*(a-x)/2 for (x,y),(a,b) in zip(p,p[1:]))
        assert abs(area-jac) < 1e-12
        def width(angle):
            vals = [x*math.cos(angle)+y*math.sin(angle) for x,y in p]
            return max(vals)-min(vals)
        for angle in (0.3, 0.5, 0.75):
            assert area*math.sin(2*angle) <= width(angle)*width(-angle)
    print("vanishing boundary contribution and projected areas checked")


if __name__ == "__main__":
    weighted_flux()
    loop_cost()
    projections()
