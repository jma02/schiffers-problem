"""Plane-wave scattering by a disk in the near-opposite scaling.

Requires numpy and scipy. This is a floating-point check, not an error bound.
"""
import numpy as np
from scipy.special import jv, hankel1
from scipy.optimize import root

pi = np.pi


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def modes(radius, order):
    m = np.arange(-order,order+1)
    return m,-(1j)**m*jv(m,radius)/hankel1(m,radius)


def frozen(A,s,b,lam,z):
    t,w = z
    T = np.array([np.cos(w),np.sin(w)])
    dT = np.array([-T[1],T[0]])
    V = np.exp(1j*t)*A
    G = s*V.real+lam*T
    return np.array([det(G,s*V.imag-b*lam*dT),det(G,s*lam*dT)]),G


def phase_roots(A,s,b,lam):
    fun = lambda z: frozen(A,s,b,lam,z)[0]
    found = []
    for t in np.arange(8)*pi/4:
        for w in np.arange(8)*pi/4:
            sol = root(fun,[t,w],tol=1.e-11)
            z = np.mod(sol.x,2*pi)
            if np.linalg.norm(fun(z)) > 1.e-10:
                continue
            if all(np.linalg.norm(np.angle(np.exp(1j*(z-p)))) > 1.e-7 for p in found):
                found.append(z)
    assert len(found) == 8
    types = [np.linalg.norm(frozen(A,s,b,lam,z)[1]) < 1.e-7 for z in found]
    assert sum(types) == 4
    return list(zip(found,types))


def disk(delta, modes, z):
    # z=(r-delta*y,c*x), y positive
    t,w = z
    c = np.sqrt(1-delta**2)
    x = w/c
    y = (t*delta+np.sqrt(t*t-c*c*x*x))/(c*c)
    r = np.hypot(x,y)
    theta = np.arctan2(y,x)
    s,b = y/r,x/r
    angles = np.array([np.arcsin(delta),pi-np.arcsin(delta)])
    m, coeff = modes
    a = coeff[None,:]*np.exp(-1j*angles[:,None]*m)
    # Derivatives in the two complex directions shift the angular order.
    nn = m[:,None]+np.arange(-2,3)
    H = hankel1(nn,r)*np.exp(1j*(nn*theta-delta*y))
    low2,low,V,high,high2 = (a@H).T
    dx = (low-high)/2
    dy = 0.5j*(low+high)
    dxx = (high2+low2-2*V)/4
    dxy = (high2-low2)/(4j)
    u = np.stack([V,dx,dy,dxx+V,dxy],axis=1)
    J = np.exp(1j*np.array([w,-w]))
    incident = np.array([J,1j*c*np.array([1.,-1.])*J,1j*delta*J,delta**2*J,
                         -c*delta*np.array([1.,-1.])*J]).T
    Z = np.array([[0.5,0.5],[-0.5j,0.5j]])@(u+incident)
    B = np.sqrt(r)*(Z.imag[:,2:]-Z.imag[:,:2]@np.linalg.solve(Z.real[:,:2],Z.real[:,2:]))
    G,H,K = B.T
    return np.array([det(G,s*H-b*K),det(G,b*H+s*K)]),G


if __name__ == "__main__":
    theta0 = 0.94
    s,b = np.sin(theta0),np.cos(theta0)
    phase_roots(np.array([1.,0.]),s,b,s/2)
    md = modes(1.15,16)
    m, co = md
    pref = np.sqrt(2/pi)*np.exp(-1j*pi/4)
    F = pref*np.sum(co*np.exp(1j*m*(theta0-pi/2-np.array([0.,pi])[:,None])),axis=1)
    A = np.array([(F[0]+F[1])/2,(F[0]-F[1])/(2j)])
    lam = s*np.linalg.norm(A)/np.sqrt(2)
    seeds = phase_roots(A,s,b,lam)
    print("F", F, "lambda",lam)
    for delta in (0.002,0.0005,0.000125):
        rc = (lam/delta)**2
        center = rc*np.array([1-s*delta,b*np.sqrt(1-delta**2)])
        offset = 2*pi*np.round(center/(2*pi))
        err = []
        signs = []
        for z0,minus in seeds:
            func = lambda zz: disk(delta,md,offset+zz)[0]
            z = root(func,z0,tol=1.e-9).x
            assert np.linalg.norm(func(z)) < 1.e-6
            assert np.linalg.norm(disk(delta,modes(1.15,22),offset+z)[0]) < 1.e-6
            step = 1.e-4*np.eye(2)
            jac = np.array([(func(z+e)-func(z-e))/(2.e-4) for e in step])
            # The two minus signs from the negative imaginary part
            # and the orientation of (x,y)->(t,xi) cancel for sin(theta)>0.
            assert abs(np.linalg.det(jac)) > 1.e-5
            signs.append(int(np.sign(np.linalg.det(jac))))
            assert (signs[-1] < 0) == bool(minus)
            assert (np.linalg.norm(disk(delta,md,offset+z)[1]) < 1.e-6) == bool(minus)
            err.append(np.linalg.norm(z-z0))
        print("delta",delta,"max phase error",max(err),"indices",sorted(signs))
        assert max(err) < 20*delta
    print("near-opposite disk checks passed")
