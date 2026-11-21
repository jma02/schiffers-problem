"""Deterministic Neumann MFS survey of one-signed boundary phase current.

Run with a Python providing NumPy; the four scalar Bessel functions use libm.
No randomized initial data or external scattering packages are used.
"""

import argparse
import ctypes
import ctypes.util
import math
import os
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def hankel_table():
    lib = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))

    def values(name, x):
        method = getattr(lib, ("_" if sys.platform == "win32" else "") + name)
        method.argtypes = [ctypes.c_double]
        method.restype = ctypes.c_double
        return np.fromiter(map(method, x), float, count=len(x))

    step = 0.002
    grid = np.arange(1, 75002) * step
    h0 = values("j0", grid) + 1j * values("y0", grid)
    h1 = values("j1", grid) + 1j * values("y1", grid)
    slopes = [-h1 * step, (h0 - h1 / grid) * step]

    def interpolate(t):
        u = t / step - 1
        i = np.floor(u).astype(int)
        if np.min(i) < 0 or np.max(i) + 1 >= len(grid):
            raise ValueError("Bessel table argument outside range")
        v = u - i
        a = (1 + 2*v) * (1-v)**2
        b = v * (1-v)**2
        c = v*v * (3-2*v)
        d = v*v * (v-1)
        return [a*h[i] + b*s[i] + c*h[i+1] + d*s[i+1] for h, s in zip([h0,h1],slopes)]

    return interpolate


def geometry(name):
    """Strictly convex curves built from positive curvature-radius densities."""
    count = 8192
    theta = np.linspace(0, 2*np.pi, count, endpoint=False)
    stretch = 1.
    if name == "disk":
        radius = np.ones(count)
    elif name.startswith("harm"):
        index = int(name[4:])
        phase = index*np.pi/9
        radius = 1 + 0.39*np.cos(2*theta) + 0.30*np.sin(3*theta + phase) + 0.17*np.cos(4*theta - 1.5*phase)
        stretch = [1., 1.6, 2.8][index%3]
    else:
        index = int(name[3:])
        # The positive coefficients have zero first complex moment for this
        # triangle of normals. Poisson smoothing preserves that constraint.
        phi = np.array([[0., 2.20, 4.12], [0., 2.85, 4.90], [0., 2.90, 3.95],
                        [0., 2.12, 4.19], [0., 1.70, 4.40]][index%5])
        weights = np.sin(np.roll(phi,-2)-np.roll(phi,-1))
        weights /= sum(weights)
        smooth = [.52,.77,.91][(index//5)%3]
        baseline = [.12,.28][(index//15)%2]
        radius = np.full(count,baseline)
        for phi_j,weight in zip(phi,weights):
            radius += (1-baseline)*weight*(1-smooth**2)/(1-2*smooth*np.cos(theta-phi_j)+smooth**2)
        stretch = [1., 1.65, 3.2][(index//30)%3]
    assert min(radius) > 0
    freq = np.fft.fftfreq(count, 1/count)
    fourier = np.fft.fft(radius)
    assert max(abs(fourier[[1,-1]]))/count < 1e-12
    fourier[[1,-1]] = 0
    denominator = 1 - freq**2
    denominator[[1,-1]] = 1
    fourier /= denominator
    support = np.fft.ifft(fourier).real
    dsupport = np.fft.ifft(1j*freq*fourier).real
    z = (support+1j*dsupport)*np.exp(1j*theta)
    tangent = 1j*np.exp(1j*theta)
    def affine(v):
        return stretch*v.real + 1j*v.imag/stretch
    z = affine(z)
    tangent = affine(tangent)
    tangent_stretch=abs(tangent)
    speed = radius*tangent_stretch
    tangent /= tangent_stretch
    perimeter = 2*np.pi*speed.mean()
    z *= 2*np.pi/perimeter
    # Uniform arclength parameter for an overresolved tabulated geometry.
    arc = np.r_[0., np.cumsum((speed+np.roll(speed,-1))*.5)]
    arc /= arc[-1]
    z = np.r_[z,z[0]]
    tangent = np.r_[tangent,tangent[0]]
    curv=perimeter/(2*np.pi*radius*tangent_stretch**3)
    curv=np.r_[curv,curv[0]]
    def sample(n, offset=0., curvature=False):
        a = (np.arange(n)+offset)/n
        pts = np.interp(a,arc,z)
        tan = np.interp(a,arc,tangent)
        if curvature:
            return pts,tan/abs(tan),np.interp(a,arc,curv)
        return pts, tan/abs(tan)
    return sample


def products(v,w):
    return np.real(v*np.conj(w))


def layer(geometry,k,directions,n,hankel,condition=False):
    """Independent exterior single-layer solve with Kress log weights."""
    z,tangent,curvature=geometry(n,.15,True)
    normal=-1j*tangent
    delta=z[:,None]-z[None,:]
    dist=abs(delta)
    np.fill_diagonal(dist,1)
    diff=(np.arange(n)[:,None]-np.arange(n)[None,:])%n
    sine=abs(2*np.sin(np.pi*diff/n))
    np.fill_diagonal(sine,1)
    logs=np.log(sine)
    orders=np.fft.fftfreq(n,1/n)
    log_fourier=np.zeros(n)
    log_fourier[1:]=-np.pi/abs(orders[1:])
    quadrature=np.fft.ifft(log_fourier).real[diff]
    h0,h1=hankel(k*dist)
    normalcos=products(delta,normal[:,None])/dist
    dnormal=-.25j*k*h1*normalcos
    normal_log=k/(2*np.pi)*h1.real*normalcos
    np.fill_diagonal(dnormal,-curvature/(4*np.pi))
    weighted_normal=(2*np.pi/n)*(dnormal-normal_log*logs)+quadrature*normal_log
    weighted_normal[np.diag_indices(n)]-=.5
    glog=-h0.real/(2*np.pi)
    np.fill_diagonal(glog,-1/(2*np.pi))
    green=.25j*h0
    np.fill_diagonal(green,.25j-(np.log(k/2)+np.euler_gamma)/(2*np.pi))
    weighted_green=(2*np.pi/n)*(green-glog*logs)+quadrature*glog
    inc=np.exp(1j*k*products(z[:,None],directions))
    ninc=1j*k*products(normal[:,None],directions)*inc
    density=np.linalg.solve(weighted_normal,-ninc)
    u=inc+weighted_green@density
    du=np.fft.ifft(1j*orders[:,None]*np.fft.fft(u,axis=0),axis=0)
    current=np.imag(np.conj(u)*du)/k
    high=np.max(current,axis=0)
    low=np.min(current,axis=0)
    score=np.maximum(low,-high)/np.maximum(abs(low),abs(high))
    winding=np.rint(np.angle(np.roll(u,-1,axis=0)/u).sum(axis=0)/(2*np.pi)).astype(int)
    min_u=np.min(abs(u),axis=0)
    tail=np.fft.fft(u,axis=0)[abs(orders)>n*.4]
    # Upper band of the spectral derivative, used only for rejecting visibly
    # unresolved cases. This number is not an a posteriori error estimate.
    res=abs(tail).sum(axis=0)/k
    cond=np.linalg.cond(weighted_normal) if condition else 0.
    return score,low,high,winding,min_u,res,n,cond


def solve(geometry,k,directions,n,source_fraction,hankel):
    zs,_=geometry(n,.31)
    # Homothetic shrinking about boundary barycenter places every source inside.
    center=zs.mean()
    zs=center+source_fraction*(zs-center)
    def kernels(npoint,offset,all_fields):
        z,tangent=geometry(npoint,offset)
        normal=-1j*tangent
        delta=z[:,None]-zs
        dist=abs(delta)
        h0,h1=hankel(k*dist)
        derivative=-k*h1/dist
        nmat=derivative*products(delta,normal[:,None])
        inc=np.exp(1j*k*products(z[:,None],directions))
        ninc=1j*k*products(normal[:,None],directions)*inc
        if not all_fields:
            return nmat,ninc
        tmat=derivative*products(delta,tangent[:,None])
        tinc=1j*k*products(tangent[:,None],directions)*inc
        return nmat,ninc,h0,inc,tmat,tinc
    matrix, incident_normal =kernels(2*n, .19, False)
    coeff,_,rank,singular=np.linalg.lstsq(matrix,-incident_normal,rcond=2e-13)
    nm,ni,gm,inc,tm,ti=kernels(4*n+13,.67,True)
    u=inc+gm@coeff
    du=ti+tm@coeff
    residual=np.max(abs(ni+nm@coeff),axis=0)/k
    current=np.imag(np.conj(u)*du)/k
    high=np.max(current,axis=0)
    low=np.min(current,axis=0)
    # One sign means positive score; max |J| is scaled out per direction.
    score=np.maximum(low,-high)/np.maximum(abs(low),abs(high))
    winding=np.rint(np.angle(np.roll(u,-1,axis=0)/u).sum(axis=0)/(2*np.pi)).astype(int)
    min_u=np.min(abs(u),axis=0)
    return score,low,high,winding,min_u,residual,rank,singular[0]/singular[rank-1]


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--shapes",default="disk,harm0,harm1,harm2,harm4,tri0,tri1,tri2,tri5,tri6,tri7,tri11,tri12,tri31,tri32,tri60")
    parser.add_argument("--ks",default="0.5,1.25,2.5,4,6.5,10,15,22")
    parser.add_argument("--angles",type=int,default=48)
    parser.add_argument("--angle-rad",type=float,default=None)
    parser.add_argument("--n",type=int,default=0)
    parser.add_argument("--source",type=float,default=.74)
    parser.add_argument("--residual",type=float,default=.025)
    parser.add_argument("--method",choices=["mfs","layer"],default="mfs")
    parser.add_argument("--condition",action="store_true")
    parser.add_argument("--verbose",action="store_true")
    options=parser.parse_args()
    evaluate=hankel_table()
    angles=(np.arange(options.angles)*2*np.pi/options.angles if options.angle_rad is None
            else np.array([options.angle_rad]))
    directions=np.exp(1j*angles)
    best=(-2.,); best_w=(-2.,); best_mod=(-1.,); eligible=0; winding_total=0; tested=0
    for name in options.shapes.split(","):
        curve=geometry(name)
        shape_best=(-2.,); wmax=0
        for k in map(float,options.ks.split(",")):
            n=options.n or max(64,int(4*k)+29)
            if options.method=="mfs":
                result=solve(curve,k,directions,n,options.source,evaluate)
            else:
                n=options.n or max(128,int(6*k)+32)
                result=layer(curve,k,directions,n,evaluate,options.condition)
            score,lo,hi,winding,mod,res,rank,cond=result
            tested+=len(score)
            good=res<options.residual
            eligible+=np.count_nonzero(good)
            winding_total+=np.count_nonzero(good & (winding!=0))
            wmax=max(wmax,max(abs(winding[good]),default=0))
            for index in np.flatnonzero(good):
                row=(float(score[index]),name,k,float(angles[index]),float(lo[index]),float(hi[index]),
                     int(winding[index]),float(mod[index]),float(res[index]),int(rank),float(cond))
                shape_best=max(shape_best,row); best=max(best,row)
                if winding[index]:
                    best_w=max(best_w,row)
                    best_mod=max(best_mod,(float(mod[index]),)+row)
            if options.verbose:
                print("case",name,k,"res",res.min(),res.max(),"excluded",np.count_nonzero(~good),
                      "nonzero winding",np.count_nonzero(good & (winding!=0)),flush=True)
        print("shape",name,"max |w|",wmax,"best",shape_best,flush=True)
    print("tested, eligible, nonzero winding",tested,eligible,winding_total)
    print("best",best)
    print("best with nonzero winding",best_w)
    print("largest sampled min modulus with nonzero winding",best_mod)


if __name__=="__main__":
    main()
