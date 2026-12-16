"""Deterministic checks for the array and the continued radial problem."""
from math import pi, log, cos, cosh, sqrt


def cells(a,n):
    b = a/(4*n*n)
    x = [a*cos(pi*(j+0.5)/n) for j in range(n)]
    # Bound the effect of moving any point of each outer circle.
    cross_error = 0
    for j in range(n):
        for l in range(j):
            sep = abs(x[j]-x[l])
            assert sep >= 2*a*(j-l)**2/n**2*(1-1.e-12)
            cross_error -= 2*log(1-2*b/sep)
    assert cross_error/n**2 <= 2/n
    for r in (0,0.15,0.5):
        kernel = [(1-r*r)/(1-2*r*cos(2*pi*j/256)+r*r) for j in range(256)]
        assert max(kernel) <= 3+1.e-12 and abs(sum(kernel)/256-1) < 1.e-12
    # The radial harmonic corrector between r and b has energy
    # 2*pi/log(b/r). Its outer derivative is 1/(b*log(b/r)).
    for ell in (sqrt(n),n*0.63,n*n):
        outer_derivative = 1/(b*ell)
        mass = 2*pi*b*outer_derivative
        assert abs(mass*ell-2*pi) < 1.e-12
        beta = n*mass/(2*pi)
        assert abs(beta*ell/n-1) < 1.e-12


def propagate(a,lam,t,beta,odd):
    # RK4 in both directions for (8), including the signed boundary term.
    f, g = (0.,1.) if odd else (1.,beta)
    def rhs(x,p):
        F,G,H = p
        q = lam-(a*a/2)*cosh(2*x)
        return (G,q*F,G*G+q*F*F)
    def shift(p,v,h):
        return tuple(x+h*y for x,y in zip(p,v))
    p = (f,g,0.)
    h = t/1000
    for j in range(1000):
        x = j*h
        A = rhs(x,p)
        B = rhs(x+h/2,shift(p,A,h/2))
        C = rhs(x+h/2,shift(p,B,h/2))
        D = rhs(x+h,shift(p,C,h))
        p = shift(p,[u+2*v+2*w+z for u,v,w,z in zip(A,B,C,D)],h/6)
    F,G,H = p
    assert abs(F*G-beta*f*f-H) < 1.e-8*(1+abs(H)+abs(F*G))
    return F,G


if __name__ == "__main__":
    for a in (0.3,2.,8.):
        for n in (3,31,125):
            cells(a,n)
    for lam in (5.,18.,31.):
        for beta in (0.,0.2,1.4,21.):
            for odd in (False,True):
                assert lam > 0.5*cosh(2)
                plus = propagate(1.,lam,1.,beta,odd)
                minus = propagate(1.,lam,-1.,beta,odd)
                assert all(abs(y) <= abs(x)+1.e-10 for x,y in zip(plus,minus))
    print("Cell spacing, Poisson bound, flux and 24 continued mode tests passed")
