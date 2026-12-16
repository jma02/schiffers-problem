"""Checks for simple-pole-at-zero.md. Standard library only."""
import cmath
from math import pi


def angles():
    count = 0
    for c0 in (1.02, 2., 17.):
        for phase in (.0, .73, 2.4):
            c = c0*cmath.exp(1j*phase)
            for theta in (0., .23, 1.73):
                alpha = 1j*cmath.exp(-1j*theta)
                beta = -1/alpha
                gamma = beta/c
                sigma = c*alpha
                delta = .7-.1j
                Y0 = .4+.8j
                X0 = c*Y0+delta
                assert abs(alpha*X0+beta*Y0+X0/sigma
                           -(alpha-gamma)*delta-sigma*Y0) < 1.e-12
                w = alpha*c/cmath.sqrt(-c)
                assert abs(abs(w)-c0**.5) < 1.e-12
                for r in (.12, .4+.8j, 2j, 2, -.71j, -1.2+.3j):
                    h = alpha/cmath.sqrt(-r)
                    j = sigma*r/cmath.sqrt(-r)
                    assert abs(abs(h*j)-abs(c)) < 1.e-12
                    assert max(abs(h), abs(j)) > 1
                    assert abs((h+1/h)-(j+1/j)-(h-j)*(1-1/(h*j))) < 1.e-12
                    if abs(1-c*r) < 1.e-9:
                        continue
                    # Search over phases for a unique visible contribution.
                    def gap(n):
                        rot = cmath.exp(2j*pi*n/4096)
                        exps = sorted([((z+1/z)*rot).real for z in [h, j]
                                       if abs(z) > 1], reverse=True)
                        return exps[0]-max([2*abs(rot.real)]+exps[1:])
                    assert max(map(gap, range(4096))) > 0
                    count += 1
    print(count, "limiting ratios and incident phases passed")


def recurrence():
    # Exact solution exp(alpha X + beta Y) in w = X - P(Y).
    # Work at a fixed Y, dividing by the value on P(Y).
    for alpha in (2j, .3-.7j, -.41+.03j):
        beta = -1/alpha
        for slope in (.56-.31j, 1.3+.24j):
            coefficients = [1.]
            for n in range(1, 23):
                coefficients.append(coefficients[-1]*alpha/n)
            for n in range(20):
                derivative = coefficients[n+1]*(alpha*slope+beta)
                lhs = (n+1)*(n+2)*slope*coefficients[n+2]
                assert abs(lhs-(n+1)*derivative-coefficients[n]) < 1.e-12


def radial():
    # The slit bound, including possible negative critical values.
    for a in range(-15, 16):
        for b in range(-15, 16):
            for r in (.1, .3, .8):
                bound = max(0., a*r+b/r, a+b)
                for n in range(101):
                    t = r+(1-r)*n/100
                    assert a*t+b/t <= bound+1.e-10
                if a+b > max(0., a*r+b/r):
                    assert a > 0 and a-b > 0
    print("Transport, derivative recurrence and radial inequalities passed")


if __name__ == "__main__":
    angles()
    recurrence()
    radial()
