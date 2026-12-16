"""Elementary checks for arbitrary-component-crossing-bound.md."""
from cmath import cos, sin, exp
from math import pi, log, sqrt
from itertools import product


def coefficients():
    for a,b in product(range(16),repeat=2):
        c=exp(1j*pi*a/8)
        angle=pi*b/8
        m=max((2,3),key=lambda n:abs((c*1j**n).real))
        u=exp(-1j*m*angle)*(c*1j**m).real
        assert abs(u)>=1/sqrt(2)-1e-12
        for j in range(16):
            a_plus=0.25*exp(1j*pi*j/8)
            a_minus=exp(1j*pi*(j+1)/8)
            H=2+3j
            incident=(c*1j**m*exp(-1j*m*angle)
                      +(c*1j**m*exp(1j*m*angle)).conjugate())/2
            assert abs(incident-u)<1e-12
            direct=incident*H.real+(c*a_plus*H+(c*a_minus*H).conjugate())/2
            outgoing=(u+c*a_plus)/2
            incoming=(u+(c*a_minus).conjugate())/2
            assert abs(outgoing)>=0.2
            assert abs(direct-outgoing*H-incoming*H.conjugate())<1e-12


def strip():
    A=10**8
    for s in (1,2,100,10000):
        L=4*pi+log(2*s)
        r=A*s*s
        # |dot(e,y)| <= 4S exp(L).
        assert (4*s)**2+8*s*r*exp(L).real < r*r/2
        for i in range(20):
            theta=i*pi/10+1j*L
            for j in range(10):
                beta=j*pi/5
                dot=4*s*(cos(theta)*cos(beta)+sin(theta)*sin(beta))
                assert abs((4*s)**2-2*r*dot)<r*r/2


def counts():
    for size in range(6):
        for qs in product(range(2,10), repeat=size):
            b=sum(q-1 for q in qs)
            cost=max(b-2,0)
            assert sum(q for q in qs if q>=4)<=4*cost
            assert sum(qs)<=2*(cost+2)


if __name__=="__main__":
    coefficients()
    strip()
    counts()
    print("Coefficient, strip and crossing costs passed.")
