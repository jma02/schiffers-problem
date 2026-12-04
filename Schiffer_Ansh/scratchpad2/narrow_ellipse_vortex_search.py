"""Floating exploration of first zeros under single-wave angular steering on ellipses."""
import ctypes
import os
import sys
import numpy as np


def special_tables(k, max_distance):
    lib = ctypes.CDLL('ucrtbase.dll') if os.name == 'nt' else ctypes.CDLL('libm.so.6')
    grid = np.arange(.002, k*max_distance+.05, .00025)
    funcs = []
    for name in ('j0', 'y0', 'j1', 'y1'):
        fn = getattr(lib, ('_' if os.name == 'nt' else '')+name)
        fn.argtypes = [ctypes.c_double]
        fn.restype = ctypes.c_double
        funcs.append(np.fromiter((fn(float(x)) for x in grid), dtype=float, count=len(grid)))
    return grid, funcs[0]+1j*funcs[1], funcs[2]+1j*funcs[3]


def run(k=6.851763375, aspect=.5, radial=0., nh=160):
    ar = np.arange(nh)*2*np.pi/nh
    az = np.arange(301)*2*np.pi/300
    depth = np.r_[np.linspace(.008,.50,28), np.linspace(.55,2,24),np.linspace(2.1,4,14)]
    ang = np.arange(0,91)*np.pi/180
    inc = np.c_[np.cos(ang),np.sin(ang)]
    def curve(theta):
        return np.c_[np.cos(theta),aspect*np.sin(theta)]*(1+radial*np.cos(3*theta))[:,None]
    def tangent(theta):
        return np.c_[-np.sin(theta),aspect*np.cos(theta)]*(1+radial*np.cos(3*theta))[:,None]+np.c_[np.cos(theta),aspect*np.sin(theta)]*(-3*radial*np.sin(3*theta))[:,None]
    wall = curve(ar)
    if radial == 0:
        rho = (.72 if aspect>=.45 else .85)
        rho=max(rho,np.sqrt((1-aspect)/(1+aspect))+.04)
        ys = np.c_[np.cos(ar)*((1+aspect)*rho+(1-aspect)/rho)/2,np.sin(ar)*((1+aspect)*rho-(1-aspect)/rho)/2]
    else:
        ys=.8*wall
    grid,h0,h1 = special_tables(k,9.)
    def kern(coords):
        return np.interp(k*abs((coords[:,0]+1j*coords[:,1])[:,None]-(ys[:,0]+1j*ys[:,1])[None,:]),grid,h0)
    rhs = -np.exp(1j*k*wall@inc.T)
    coeff = np.linalg.lstsq(kern(wall),rhs,rcond=4e-14)[0]
    wpos = curve(az)
    vel = tangent(az)
    normal=vel[:,[1,0]] * np.array([1,-1])[None,:]
    normal/=np.linalg.norm(normal,axis=1)[:,None]
    ds=wpos[:,None,:]-ys[None,:,:]
    ll=np.linalg.norm(ds,axis=2)
    deriv=-k*np.interp(k*ll,grid,h1)*np.einsum('bsd,bd->bs',ds,normal)/ll
    press=np.exp(1j*k*wpos@inc.T)
    q=1j*k*(normal@inc.T)*press+deriv@coeff
    residual=np.max(abs(press+kern(wpos)@coeff))
    # Distorted radial coordinates are injective on all these star-shaped ellipses.
    rr=np.c_[np.cos(az),np.sin(az)]
    pp=(wpos[None,:,:]+depth[:,None,None]*rr[None,:,:]).reshape(-1,2)
    U=np.empty((len(pp),len(ang)),dtype=complex)
    for lo in range(0,len(pp),450):
        sub=pp[lo:lo+450]
        U[lo:lo+len(sub)]=np.exp(1j*k*sub@inc.T)+kern(sub)@coeff
    U=U.reshape(len(depth),len(az),len(ang));U/=abs(U)
    vr=np.angle(U[1:]*U[:-1].conj()); va=np.angle(U[:,1:]*U[:,:-1].conj())
    iw=vr[:,:-1]+va[1:]-vr[:,1:]-va[:-1]
    nzero=np.count_nonzero(abs(iw)>5,axis=(0,1))
    uq=q/abs(q);ds=np.angle(uq[1:]*uq[:-1].conj());da=np.angle(uq[:,1:]*uq[:,:-1].conj())
    qw=ds[:,:-1]+da[1:]-ds[:,1:]-da[:-1]
    print('k,aspect,radial',k,aspect,radial,'MFS interpolation residual',residual,'source l1',abs(coeff).sum(0).max());print('winding counts by incidence',[(i,int(v)) for i,v in enumerate(nzero) if i==0 or v!=nzero[i-1]])
    print('conormal zeros in (theta,incidence) at angles',np.nonzero(abs(qw)>5)[1], 'minimum q',abs(q).min());return nzero


if __name__ == '__main__':
    run(*[float(t) for t in sys.argv[1:]])
