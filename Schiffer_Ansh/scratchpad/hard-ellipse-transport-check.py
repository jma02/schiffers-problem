"""Arithmetic checks of the pure-incident transport identities in elliptic coordinates."""
from cmath import exp, sqrt
from math import pi


def coordinates(r, u, lam):
    a, b = r*u, r/u
    z, w = a+lam/a, b+lam.conjugate()/b
    za, wb = a-lam/a, b-lam.conjugate()/b
    return ((z+w)/2, (z-w)/(2j), (za+wb)/2, 1j*(za-wb)/2,
            (za-wb)/(2j), (za+wb)/2)


def principal_large_u(r, y, lam):
    a, b = r-lam.conjugate()/r, r-lam/r
    first = 1j*y + sqrt(a*b-y*y)
    second = 1j*y - sqrt(a*b-y*y)
    return max((first/a, second/a), key=abs)


def check():
    residual = 0.
    endpoint_error = 0.
    count = 0
    for gamma in (0.,.31,1.02,pi/2):
        lam = 1.3*exp(2j*gamma)
        for rr in (100.,1e4):
            for phi in (.4,.7):
                r=rr*exp(1j*phi)
                for growth in (.3,1.,2.,4.,7.):
                    u=rr**growth*exp(.23j)
                    s,y,sl,st,yl,yt=coordinates(r,u,lam)
                    a,b=r*u,r/u
                    zder,wder=a-lam/a,b-lam.conjugate()/b
                    # The second formula has cancellation at very large u.
                    # Scale to the size of its two computed terms.
                    residual=max(residual,abs(sl*yl+st*yt)/(abs(sl*yl)+abs(st*yt)),
                                 abs(sl*sl+st*st-zder*wder)/(abs(sl)**2+abs(st)**2))
                    if abs(u)/abs(r)**2>.02:
                        # The exactly constant-y incident transport branch.
                        H=(20*abs(r*u)/.02)**(1/3)
                        r1=sqrt(H**2-r.imag**2).real+1j*r.imag
                        u1=principal_large_u(r1,y,lam)
                        _,yy,*_=coordinates(r1,u1,lam)
                        assert abs(yy-y)<1e-10*abs(y)
                        assert abs(u1)/abs(r1)**2<.004
                        endpoint_error=max(endpoint_error,abs(r1*u1/(r*u)-1))
                    count+=1
    print(f"{count} cases; largest scaled conformality residual {residual:.3g}; "
          f"stage-one maximum relative change in r*u {endpoint_error:.3g}")


if __name__=="__main__":
    check()
