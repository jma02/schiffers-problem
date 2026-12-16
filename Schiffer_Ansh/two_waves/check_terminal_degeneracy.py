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
    # In dimension two, one null vector shared by both matrices forces a
    # multiple of the same square. Test the vertical direction.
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
    print("common null vector and vertical mixed term checked")


def vertical_arcs():
    # Rank one. In coordinates v=y+ix take F_1=Re(v-lambda*t).
    # With the projected row Re(i*v^2) the pure x derivative of
    # order two is zero. The mixed term forces lambda=0 on a zero arc.
    for lam in (-3, 0, 2):
        for n in (2, 4, 6, 8):
            t = 10.0**(-n)
            value = lambda x: (1j*(lam*t+1j*x)**2).real
            assert value(0) == 0
            assert abs((value(t)-value(-t))/(2*t*t)+2*lam) < 1e-13
            assert (value(t) == 0) == (lam == 0)
    # Rank zero. A quadratic critical point in an explicit nonlinear
    # coordinate, with critical value o(t) of each possible sign.
    # f(v)=(u+u^2/4)^2-c where u=v-v_c, zeta=u+u^2/4.
    for sign in (-1, 0, 1):
        for branch in (-1, 1):
            previous = 2.0
            for n in (2, 4, 6, 8):
                t = 10.0**(-n)
                vc = (1+1j)*t*t
                c = sign*t**1.5
                for j in range(11):
                    h = j/100
                    a = branch*math.sqrt(abs(c)+h*h)
                    zeta = a+1j*h if c >= 0 else h+1j*a
                    u = 2*zeta/(1+cmath.sqrt(1+zeta))
                    v = vc+u
                    assert abs(((u+u*u/4)**2).real-c) < 1e-15
                    if j == 0:
                        ratio = abs(v)/math.sqrt(t)
                        assert ratio < previous
                        previous = ratio
                        assert abs(t+(v*v).real) > t/2
    print("vertical arcs at ranks one and zero checked")


if __name__ == "__main__":
    frozen_flow()
    rectangle()
    jacobian()
    forms()
    vertical_arcs()
