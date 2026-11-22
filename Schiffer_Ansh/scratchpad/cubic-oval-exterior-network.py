"""Numerical exploration of nonzero barriers for e^(16ix), not an interval certificate."""
import ctypes
import importlib.util
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p/'gaussian-beam-nested-ovals.py').is_file())
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location("beam_cubic", ROOT / "gaussian-beam-nested-ovals.py")
beam = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = beam
spec.loader.exec_module(beam)

k = 16
curve = beam.geometry(k)[0]
bessel = beam.bessel_real


def frame(count, shift=0):
    return curve.frame(2*np.pi*(np.arange(count)+shift)/count)[0]


def kernel(x):
    return .25*(1j*bessel("j0", x)-bessel("y0", x))


def mfs(count=224, radius=.74):
    z = frame(2*count)
    src = radius*frame(count)
    matrix = kernel(k*abs(z[:, None]-src))
    coeff = np.linalg.lstsq(matrix, np.exp(1j*k*z.real), rcond=1.5e-14)[0]
    z = frame(4*count, .37)
    error = np.exp(1j*k*z.real)-kernel(k*abs(z[:, None]-src))@coeff
    return src, coeff, max(abs(error)), np.mean(abs(error)**2)**.5


def cylindrical(orders, x):
    lib = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))
    fn = getattr(lib, "_jn" if sys.platform == "win32" else "jn")
    fn.argtypes = [ctypes.c_int, ctypes.c_double]
    fn.restype = ctypes.c_double
    return np.array([[fn(int(n), v) for v in x] for n in orders])


def spectrum(src, coeff, degree):
    orders = np.arange(-degree, degree+1)
    j = cylindrical(abs(orders), k*abs(src))
    j[orders < 0] *= (-1.)**orders[orders < 0,None]
    return orders, .25j*(j*np.exp(-1j*orders[:,None]*np.angle(src)))@coeff


def hankels(r, degree):
    t = k*np.atleast_1d(r)
    vals = np.empty((len(t), degree+1), dtype=complex)
    for i in [0,1]:
        vals[:,i] = bessel("j"+str(i), t)+1j*bessel("y"+str(i), t)
    for i in range(1,degree):
        vals[:,i+1] = 2*i/t*vals[:,i]-vals[:,i-1]
    return vals


def far_coverage(src, coeff, dx=.025, nang=512):
    modes, a = spectrum(src, coeff, 108)
    radii = np.arange(2.57, 181, dx)
    h = hankels(radii, 108)[:,abs(modes)]*a
    h[:,modes<0] *= (-1.)**modes[modes<0]
    global_bound = np.sum(abs(h),axis=1)
    safe = np.flatnonzero(global_bound < .995)[0]
    compare = [round((r-2.57)/dx) for r in [3,5,10,20,40,80,160]]
    print("Fourier outgoing l1 at radii", list(zip(radii[compare], global_bound[compare])),
          "conservative safe", radii[safe],flush=True)
    theta = 2*np.pi*np.arange(nang)/nang
    mins = []
    unsafe = []
    for i in range(0,safe+1,64):
        hh = h[i:min(safe+1,i+64)]
        fr = np.zeros((len(hh),nang), dtype=complex)
        fr[:,modes%nang] = hh
        rr = radii[i:i+len(hh)]
        scattered = np.fft.ifft(fr,axis=1)*nang
        total = np.exp(1j*k*rr[:,None]*np.cos(theta))-scattered
        mins.extend(np.min(abs(total),axis=1))
        unsafe.extend(np.max(abs(scattered),axis=1))
    mins=np.array(mins)
    unsafe=np.array(unsafe)
    ii=np.flatnonzero(unsafe>.99)
    print("last sample radius with |scat|>.99", radii[ii[-1]] if len(ii) else None,flush=True)
    for lo,hi in [(2.57,5),(5,10),(10,20),(20,40),(40,80),(80,160)]:
        band=(radii[:len(mins)]>=lo)&(radii[:len(mins)]<hi)
        if np.any(band):
            p=np.flatnonzero(band)[np.argmin(mins[band])]
            print("annulus",lo,hi,"sample min",mins[p],"at radius",radii[p],flush=True)


def field_at(points, src, coeff, step=.001):
    flat = np.asarray(points).ravel()
    limit = k*(max(abs(flat))+max(abs(src)))+1
    tab = np.arange(1,int(limit/step)+2)*step
    val = kernel(tab)
    der = .25*step*(-1j*bessel('j1',tab)+bessel('y1',tab))
    result = np.empty_like(flat)
    for j in range(0,len(flat),120):
        z=flat[j:j+120]
        u=k*abs(z[:,None]-src)/step-1
        a=u.astype(int)
        u-=a
        v=1-u
        h=(v*v*(1+2*u)*val[a]+u*u*(1+2*v)*val[a+1]
           +u*v*v*der[a]-u*u*v*der[a+1])
        result[j:j+len(z)]=np.exp(1j*k*z.real)-h@coeff
    return result.reshape(np.asarray(points).shape)


def interpolation_bound(values, strip, maxmod, sample_error=0.):
    # Degree-nine Lagrange interpolation at nodes j-4,...,j+5. Replacing
    # the nine-degree interpolant by the chord costs at most 1.856 times
    # the maximum second difference in that stencil.
    h=2*np.pi/values.shape[-1]
    w=np.roll(values,-1,axis=-1)
    dv=w-values
    mix=np.clip(-np.real(values*np.conj(dv))/np.maximum(abs(dv)**2,1e-40),0,1)
    mid=values+mix*dv
    unit=mid/np.maximum(abs(mid),1e-30)
    chord=np.minimum(np.real(values*np.conj(unit)),np.real(w*np.conj(unit)))
    sec=abs(w+np.roll(values,1,axis=-1)-2*values)
    d2=np.maximum.reduce([np.roll(sec,j,axis=-1) for j in range(-4,4)])
    tail=3600*maxmod*(h/strip)**10
    return np.min(chord-1.856*d2,axis=-1)-tail-10*sample_error


def loop_network():
    src,coeff,er,rms=mfs(448,.9)
    print('MFS 448',er,rms,sum(abs(coeff)),flush=True)
    n=16384
    wall=frame(n)
    direction=wall/abs(wall)
    outer=2.7
    # Adjacent loop radii on each physical ray differ by < .15.
    fractions=np.arange(1,11)/10
    levels=(1-fractions[:,None])*wall+fractions[:,None]*outer*direction
    uu=field_at(levels,src,coeff)
    print('inner loop minima',np.min(abs(uu),axis=1),'max radial layer',max(outer-abs(wall))/10,flush=True)
    print('inner interpolation lower',interpolation_bound(uu,1/128,500),flush=True)
    modes,a=spectrum(src,coeff,138)
    rr=np.arange(outer,71.3,.15)
    h=hankels(rr,138)[:,abs(modes)]*a
    h[:,modes<0]*=(-1.)**modes[modes<0]
    print('outgoing norm at last ring',np.sum(abs(h[-1])),flush=True)
    nang=16384
    theta=2*np.pi*np.arange(nang)/nang
    mins=[]; lower=[]
    for j in range(0,len(rr),24):
        v=h[j:j+24]
        pol=np.zeros((len(v),nang),complex)
        pol[:,modes%nang]=v
        val=np.exp(1j*k*rr[j:j+len(v),None]*np.cos(theta))-np.fft.ifft(pol,axis=1)*nang
        mins.extend(np.min(abs(val),axis=1))
        lower.extend(interpolation_bound(val,np.minimum(.06,8/(k*rr[j:j+len(v)])),5000))
    mins=np.array(mins)
    print('circle minimum',min(mins),'at',rr[np.argmin(mins)],'first 14',mins[:14],flush=True)
    print('interpolation-tested circle minimum',min(lower),'at',rr[np.argmin(lower)],flush=True)
    for low,high in [(2.7,4),(4,6),(6,12),(12,30),(30,71.3)]:
        print('loop band',low,high,min(mins[(rr>=low)&(rr<high)]),flush=True)
    # Select one ray of particularly strong amplitude as the common connector.
    rays=np.arange(n)[::128]
    inside=np.linspace(.1,1,240)[:,None]
    inside_pts=(1-inside)*wall[rays]+inside*outer*direction[rays]
    m1=np.min(abs(field_at(inside_pts,src,coeff)),axis=0)
    rr2=np.arange(outer,rr[-1]+.004,.005)
    nn=hankels(rr2,138)[:,abs(modes)]*a
    nn[:,modes<0]*=(-1.)**modes[modes<0]
    m2=np.ones(len(rays))
    ang=np.angle(direction[rays]); ff=np.exp(1j*modes[:,None]*ang)
    for j in range(0,len(rr2),256):
        v=nn[j:j+256]
        vv=np.exp(1j*k*rr2[j:j+len(v),None]*direction[rays].real)-v@ff
        m2=np.minimum(m2,np.min(abs(vv),axis=0))
    mm=np.minimum(m1,m2); j=np.argmax(mm)
    print('connector outer-wall parameter',2*np.pi*rays[j]/n,'ray physical angle',ang[j],'min',mm[j],flush=True)


if __name__=='__main__' and '--network' in sys.argv:
    loop_network()
elif __name__=="__main__":
    for rho in [.72,.78,.84,.9]:
        src, coeff, er, rms = mfs(224,rho)
        print("trial",rho,"sup sampled residual",er,"rms",rms,"charge l1",sum(abs(coeff)),flush=True)
        if rho==.78:
            far_coverage(src,coeff)
