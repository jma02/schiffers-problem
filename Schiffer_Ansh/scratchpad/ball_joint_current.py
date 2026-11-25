"""Exact joint accessible-volume and dipole current test in a 3D enclosing ball."""

from fractions import Fraction as F
from math import factorial, isqrt

from ball_endpoint_pairing import ball_flux_bound, check


PLO, PHI = F("3.1415926"), F("3.1415927")
ALO, AHI = F("4.49340"), F("4.49342")
BLO, BHI = F("5.76344"), F("5.76348")
K = F("4.530")


def square_root_upper(value):
    scale = 10**8
    return F(isqrt(value.numerator*scale**2//value.denominator)+1,scale)


def cube_root_upper(value):
    scale = 10**7
    lo, hi = 0, scale
    assert value <= 1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if F(mid,scale)**3 >= value:
            hi=mid
        else:
            lo=mid
    return F(hi,scale)


def bessel_values(z):
    terms = [(-1)**j*z**(2*j)/factorial(2*j) for j in range(15)]
    return (sum(t/((2*j+1)*(2*j+3)) for j,t in enumerate(terms)),
            sum(t/(2*j+3) for j,t in enumerate(terms)))


def check_eigenvalue_brackets():
    err = F(6)**30/factorial(30)
    for z,sgn in ((ALO,1),(AHI,-1)):
        assert sgn*bessel_values(z)[0] > err
    for z,sgn in ((BLO,1),(BHI,-1)):
        a,b=bessel_values(z)
        assert sgn*(a-b) > 2*err


def marked_budget(eta, nr=1024, nt=1024):
    """Bound 6m + integral_Q |X|² using H+4G and a positive-part integral."""
    scale=10**7
    f_lo=3*(1+ALO**2)*ALO**2/(2*PHI)
    f_hi=3*(1+AHI**2)*AHI**2/(2*PLO)
    err=F(5)**30/factorial(30)
    total=0
    ang2=nt**2
    for i in range(nr):
        rlo,rhi=F(i,nr),F(i+1,nr)
        xlo,xhi=ALO*rlo,AHI*rhi
        v,d=bessel_values((xlo+xhi)/2)
        ev,ed=(xhi-xlo)/16+err,(xhi-xlo)/8+err
        vl=max(0,abs(v)-ev)
        dl=max(0,abs(d)-ed)
        hv=int(scale*f_lo*vl**2)
        hd=int(scale*f_lo*dl**2)
        gg=int(scale*f_lo*rlo**2*vl**2)
        xu=1+int(scale*f_hi*(rhi**2*(abs(d-v)+ed+ev)**2
                             +AHI**2*rhi**4*(abs(v)+ev)**2))
        row=0
        for j in range(nt):
            sm=ang2-(j+1)**2
            sp=ang2-j**2
            upper=(600*scale*ang2**2+100*xu*sp**2
                   -171*ang2*((hd+4*gg)*sm+hv*(ang2+j**2)))
            row += max(0,upper)
        total += ((i+1)**3-i**3)*row
    integral=F(4,3)*PHI*total/(nr**3*nt*100*scale*nt**4)
    return F(171,100)*2*(BHI**2+4)*eta+integral


def tal_mass(m):
    """Upper bound on L² mass, using the radial Talenti comparison."""
    rad=cube_root_upper(3*m/(4*PLO))
    z=K*rad
    assert 0 < z < PLO
    # Along a radial fraction t, j0(tz)/j0(z) increases in z since
    # z*cot(z) strictly decreases. Bound the radial average at this z.
    denom=sum((-1)**j*z**(2*j)/factorial(2*j+1) for j in range(10))
    avg=sum((-1)**j*2**(2*j+2)*z**(2*j)/factorial(2*j+3) for j in range(11))
    assert denom > 0
    return 6*m*avg/denom**2


def certify():
    check()
    ball_flux_bound()
    check_eigenvalue_brackets()
    eta=(K**2-ALO**2)/(BLO**2-K**2)
    budget=marked_budget(eta)
    print("joint budget",float(budget))
    assert budget < F("4.4")
    coefficient=square_root_upper(2*PHI/3)/ALO
    lower=4*PLO*(F(2,3)-F("0.218")-(K-ALO)**2/3)
    worst=F(0)
    j=0
    while 6*F(j,1000) < budget:
        mlo=F(j,1000)
        mhi=F(j+1,1000)
        norm2=tal_mass(mhi)
        bound=coefficient*(square_root_upper((13+K*K*norm2)*(budget-6*mlo))
                          +2*AHI*square_root_upper(eta*norm2))
        worst=max(worst,bound)
        j+=1
    print("dipole upper",float(worst),"observed lower",float(lower))
    assert worst < lower


if __name__ == "__main__":
    certify()
