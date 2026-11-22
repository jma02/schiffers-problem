"""One-mode inverse shape Born series on a genuinely prolate 3D spheroid.

Dimensionless focal half-distance c=kf=1, m=n=1. The exact finite-order
error theorem in prolate-shape-born-and-receivers.md uses no integration
output. This NumPy calculation independently illustrates its accuracy.
"""
import math
import numpy as np
from numpy.polynomial.polynomial import polyval, polymul


def angular_eigenvalue(size):
    degrees = np.arange(1, 2*size, 2)
    def b(l):
        return np.sqrt((l*l-1)/(4*l*l-1))
    diagonal = degrees*(degrees+1)+b(degrees)**2+b(degrees+1)**2
    off = b(degrees[:-1]+1)*b(degrees[:-1]+2)
    return np.linalg.eigvalsh(np.diag(diagonal)+np.diag(off,1)+np.diag(off,-1))[0]


def jet(z, u, up, lam, degree):
    v = [complex((lam-1)/(z*z-1))]
    y = [u, up]
    for n in range(degree-1):
        if n:
            prev2 = v[n-2] if n>=2 else 0
            v.append(-(2*z*v[-1]+prev2)/(z*z-1))
        rhs = sum(v[j]*y[n-j] for j in range(n+1))-y[n]
        y.append(rhs/((n+1)*(n+2)))
    return np.asarray(y)


def jost(target, lam, start=48, step=.40, degree=18):
    # u ~ (-i)^(n+1)*exp(iz); outgoing asymptotic series at a distant start.
    A = [1.+0j]
    for p in range(degree):
        A.append((p*(p+1)*A[p]-(lam-1)*sum(A[p::-2]))/(2j*(p+1)))
    t = 1/start
    w = polyval(t,A)
    wp = -t*t*polyval(t,[j*A[j] for j in range(1,len(A))])
    u = -np.exp(1j*start)*w
    up = -np.exp(1j*start)*(1j*w+wp)
    count = math.ceil((start-target)/step)
    h = (target-start)/count
    for j in range(count):
        series = jet(start+j*h,u,up,lam,degree)
        u = polyval(h,series)
        up = polyval(h,np.arange(1,len(series))*series[1:])
    return u,up


def inverse_coefficients(z,u,up,lam,count):
    factor = 1j*polymul(jet(z,u,up,lam,count),jet(z,u,up,lam,count))[:count]
    series = [0j]
    for n in range(count):
        rhs = np.zeros(n+1,complex)
        power = np.asarray([1.+0j])
        for a in factor[:n+1]:
            rhs[:len(power)] += a*power
            power = polymul(power,series)[:n+1]
        series.append(rhs[n]/(n+1))
    return np.asarray(series)


def main():
    z0 = 4.
    lam = angular_eigenvalue(24)
    assert abs(lam-angular_eigenvalue(36)) < 1e-13
    u,up = jost(z0,lam)
    ucheck,vcheck = jost(z0,lam,start=72,step=.26,degree=22)
    print("angular eigenvalue, radiation flux, independent integration error",
          lam,(u.conjugate()*up).imag,max(abs(u-ucheck),abs(up-vcheck)))
    assert abs((u.conjugate()*up).imag-1)<2e-13
    assert max(abs(u-ucheck),abs(up-vcheck))<2e-13
    T0 = u.real/u
    A = inverse_coefficients(z0,u,up,lam,8)
    for z in (4.008,4.020,4.15):
        uz,_ = jost(z,lam,start=72,step=.26,degree=22)
        h = uz.real/uz - T0
        errors = [abs(z0+polyval(h,A[:p+1])-z) for p in (1,2,3,4,6,8)]
        print(f"ka={z:.3f}, |change of normalized mode|={abs(h):.9f}; "
              f"errors at orders 1,2,3,4,6,8:", " ".join(f"{v:.3e}" for v in errors))
        assert errors[3] < errors[1] < errors[0] and errors[-1]<2e-6


if __name__ == "__main__":
    main()
