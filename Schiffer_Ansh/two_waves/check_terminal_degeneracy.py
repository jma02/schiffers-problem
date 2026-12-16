"""Finite checks for terminal-null-vector.md. Standard library only.

The scalar flow below is an example of the change of variables in (8).
It is not an approximation to the actual scattering solution.
"""
import cmath
import math


def frozen_flow():
    # dP/dw = z P, Phi(z,w,Q) = exp(zw) Q at w_b=0.
    # Move w around many loops while z advances slowly. dQ = -w Q dz.
    for turns in (1, 11, 137):
        dz = 0.015
        w = 0.033+0.008j
        z = 0.37-0.12j
        # w(t)=w exp(2 pi i turns t), z(t)=z+dz t
        for t in (0.07, 0.36, 0.91):
            b = 2j*math.pi*turns
            W, Z = w*cmath.exp(b*t), z+dz*t
            F = w*(cmath.exp(b*t)-1)/b
            logP = Z*W-z*w-dz*F
            P = cmath.exp(logP)
            Q = P*cmath.exp(-Z*W)
            assert abs(Q*cmath.exp(z*w)-cmath.exp(-dz*F)) < 1e-13
            assert abs(P-cmath.exp(z*(W-w))) < 3*abs(w)*dz
    print("frozen flow with winding checked")


def rectangle():
    for m in (1, 2, 4, 9):
        a = 1/(36*m)
        alpha = math.pi/(2*a)
        c = (1+math.exp(-alpha*a))/2
        eps = 0.02
        f = lambda x, v: math.exp(alpha*x)*math.cos(alpha*v)-c+eps*(x*x+v*v)
        assert f(0, 0) > 0
        # cos(pi/2)=0 exactly. Avoid roundoff times a huge exponential.
        assert -c+eps*(1+a*a) < 0
        for i in range(201):
            v = a*(i/100-1)
            assert f(-a, v) < 0
            assert ((1+1j*v)**m).real > 0.75
            for j in range(101):
                x = -a+(1+a)*(j/100)
                assert ((x+1j*v)**m).real > -1/32
    print("barrier and signs checked for four leading orders")


def jacobian():
    for real in range(-8, 9):
        for imag in range(-5, 6):
            a = complex(real, imag)
            for b in (0.04*a+0.03j, -0.04*a+0.02, 0.03j*a):
                dx = a+b
                dy = 1j*(a-b)
                area = dx.real*dy.imag-dx.imag*dy.real
                cost = abs(dx)**2+abs(dy)**2
                assert abs(area-(abs(a)**2-abs(b)**2)) < 1e-11
                assert cost <= 4*area+0.02
    print("energy and signed Jacobian bounds checked")


def forms():
    # In dimension two, a null vector for each matrix forces a
    # multiple of the same square. Check also the vertical exception.
    for p, q in ((1, 0), (0, 1), (3, -2)):
        for c in (-4, 0, 5):
            a, b, d = c*q*q, -c*p*q, c*p*p
            assert a*p+b*q == b*p+d*q == 0
            for x in range(-4, 5):
                y = x+3
                assert a*x*x+2*b*x*y+d*y*y == c*(q*x-p*y)**2
    # For mu real, the vertical null tangent is imaginary. An imaginary
    # H has zero diagonal test here but may have a nonzero mixed term.
    assert (1j*(1j)**2).real == 0 and (1j*1j*1).real != 0
    print("common null vector and exceptional vertical case checked")


if __name__ == "__main__":
    frozen_flow()
    rectangle()
    jacobian()
    forms()
