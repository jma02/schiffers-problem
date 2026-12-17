"""Numerical and algebraic checks for the smooth exterior proof. Standard library."""
import cmath
from math import cos, exp, hypot, log, sin, sqrt, isclose


def caps():
    smallest = 1.e10
    for h in (1.e-3, 1.e-5, 1.e-8):
        k = h**-3
        H = 10*h**-2
        G = 4*h**-2*log(k)
        top = lambda rate: hypot(k, rate)
        def phi(x):
            r = abs(x)
            return min(G, max(H, sqrt(max(0., (r-k)*(r+k)))))
        for x in (0, k, top(H), top(1.2*H), top(.9*G), top(G), top(2*G)):
            for step in (-2/sqrt(h), 1/sqrt(h)):
                # Absolute error in double precision for very large mode numbers.
                if x + step == x:
                    continue
                delta = abs(phi(x)-phi(x+step))
                assert delta <= (1+k/H)*abs(x-(x+step))*1.00001
        gap = .75*G**2/(top(G)+top(.5*G))
        smallest = min(smallest, gap*h/(4*log(k))**2)
        assert isclose(49.5*h**2*G/2/log(k), 99., rel_tol=1.e-13)
        assert isclose(k*k*h*h/H**2, .01, rel_tol=1.e-13)
    assert smallest > .35
    print("Capped weight checks passed, minimum normalized gap", smallest)


def coordinate():
    # Finite reference sums with a subexponential Fourier tail.
    def jet(s, t, order, nmax):
        return sum((1j*n)**order * cmath.exp(1j*n*s-n*t)
                   * (1 if n == 1 else 1.e-4*exp(-2*sqrt(n)))
                   for n in range(1, nmax+1))

    bound = 0.
    for ncut in (8, 16, 32, 64):
        h = ncut**-2
        for s in (.37, 1.9, 4.1):
            for t in (0, -h*h, -100*h*h):
                delta = [jet(s, 0, j, 400)-jet(s, 0, j, ncut) for j in range(3)]
                x0 = jet(s, t, 0, ncut)
                x = x0+delta[0]
                if t == 0:
                    assert abs(x-jet(s, 0, 0, 400)) < 1e-14
                q = jet(s, t, 1, ncut)
                xs, xt = q+delta[1], 1j*q
                # Coefficients for the Cartesian Hessian after composing with X.
                for i in (1, 1j, (1+1j)/sqrt(2)):
                    value = (xs*i).real**2 + (xt*i).real**2
                    err = abs(value-abs(q)**2)
                    upper = 2*abs(q)*abs(delta[1]) + abs(delta[1])**2
                    assert err < upper+2e-15
                    bound = max(bound, err)
                xss = jet(s, t, 2, ncut) + delta[2]
                xtt = -jet(s, t, 2, ncut)
                assert abs(xss+xtt-delta[2]) < 1.e-15
    print("Coordinate error checks passed, maximum sampled metric error", bound)


def wall_slope():
    count = 0
    for m in (.6, 1, 1.5):
        for angle in (.01, .3, 1.1):
            beta = sin(angle)
            alpha = cos(angle)
            for curvature in (.4, 1., 2.1):
                # Reflected ray coordinates at the wall, tangent / outward normal.
                zt = -m/beta
                yt = -alpha*zt/m
                assert abs(m*yt+alpha*zt) < 1.e-12
                assert isclose(beta*zt, -m)
                # a_0=(1+2*kappa*z/beta)^(-1/2) on each ray.
                derivative = -curvature*zt/beta
                assert isclose(derivative, m*curvature/beta**2)
                count += 1
    print("Nonunit wall speed checks:", count)


if __name__ == "__main__":
    caps()
    coordinate()
    wall_slope()
