"""Numerical two-sided Laurent collar for one physical incident plane wave.

The exterior Dirichlet data at the top of the strip are evaluated with the
physical Kress solver. Angular weights keep continuation numerically stable.
The computations check the mechanism; the uniform theorem uses Green bounds.
"""
import importlib.util
from pathlib import Path
import sys

import numpy as np

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("oval_model", here/"gaussian-beam-nested-ovals.py")
model = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = model
spec.loader.exec_module(model)


def multiplier(coefficients, frequencies, weights, value):
    result = np.zeros_like(value)
    for shift, v in coefficients.items():
        if shift == 0:
            result += v[:, None]*value
        elif abs(shift) < len(frequencies):
            src = slice(None, -shift) if shift > 0 else slice(-shift, None)
            dst = slice(shift, None) if shift > 0 else slice(None, shift)
            balance = abs(frequencies[dst])-abs(frequencies[src])
            result[:, dst] += (v[:, None]*np.exp(weights[:, None]*balance)*value[:, src])
    return result


def potential(curve, positions):
    terms = {1: curve.radius*np.exp(positions)}
    for j, a in enumerate(curve.harmonics, 1):
        if a:
            terms[-j] = -j*a*np.exp(-j*positions)
    coefficients = {}
    for p, v in terms.items():
        for q, w in terms.items():
            shift = p-q
            coefficients[shift] = coefficients.get(shift, 0)+curve.k**2*v*w.conj()
    return coefficients


def run(m, steps, cutoff, physical_count=768):
    k, power, amplitude = 2.5, 4, 13
    original, _ = model.geometry(k)
    terms = original.harmonics+(0.,)*(m-1-len(original.harmonics))+(m**-power,)
    curve = model.Curve(original.center,original.radius,terms,k)
    depth = ((power-1)*np.log(m)+np.log(np.log(m))+np.log(amplitude))/m
    length = 2*depth
    original_wall = model.Wall(original, physical_count)
    wall = model.Wall(curve, physical_count)

    # Use a well illuminated nonzero mark, then align the high coefficient.
    ref_index = np.argmax(abs(original_wall.q_ds))
    eta = original_wall.normal[ref_index]
    angle = original_wall.theta[ref_index]
    j = round((m*angle+np.angle(eta))/(2*np.pi))
    angle = (2*np.pi*j-np.angle(eta))/m
    mark = np.exp(1j*angle)
    native_q = np.sum(np.fft.fft(original_wall.q_ds)/physical_count
                      *np.exp(1j*np.fft.fftfreq(physical_count)*physical_count*angle))
    abs_n = np.abs(np.arange(-cutoff,cutoff+1))
    n = np.arange(-cutoff,cutoff+1)
    nz = np.maximum(abs_n,1)
    count = 2**int(np.ceil(np.log2(2*cutoff+2)))
    top = curve.f(np.exp(length+1j*model.directions(count)))
    boundary = np.empty(count,complex)
    for j in range(0,count,128):
        p = top[j:j+128]
        kr = k*abs(p[:,None]-wall.points)
        kernel = .25*(1j*model.bessel_real("j0",kr)-model.bessel_real("y0",kr))
        boundary[j:j+len(p)] = np.exp(1j*k*p.real)-kernel@wall.q_ds*wall.dt
    b = (np.fft.fft(boundary)/count)[n % count]
    s = np.linspace(0,length,steps+1)
    w = depth-s/2
    h = length/steps
    trap = np.full(steps+1,h)
    trap[[0,-1]] *= .5
    sn = s[:,None]*abs_n
    sinh_l = np.sinh(length*nz)
    half = np.sinh(sn)/sinh_l
    half[:,cutoff] = s/length
    free = half*b*np.exp(w[:,None]*abs_n)
    lo,hi = np.minimum.outer(s,s),np.maximum.outer(s,s)
    G = (np.sinh(lo[:,:,None]*abs_n)*np.sinh((length-hi[:,:,None])*abs_n)
         / (nz*sinh_l))
    G[:,:,cutoff] = lo*(length-hi)/length
    G *= np.exp((w[:,None]-w[None,:])[:,:,None]*abs_n)*trap[None,:,None]
    ext_pot = potential(curve,s)
    val = free.copy()
    for iteration in range(200):
        f = multiplier(ext_pot,n,w,val)
        newer = free+np.einsum("ijn,jn->in",G,f)
        error = np.max(np.sum(abs(newer-val),axis=1))
        val = newer
        if error < 5e-13:
            break
    else:
        raise ValueError("Exterior strip iteration did not converge")
    f = multiplier(ext_pot,n,w,val)
    der = np.sinh((length-s[:,None])*abs_n)/sinh_l
    der[:,cutoff] = (length-s)/length
    lin = abs_n/sinh_l
    lin[cutoff] = 1/length
    q = (b*lin*np.exp(depth*abs_n)
         +np.sum(der*np.exp((depth-w[:,None])*abs_n)*trap[:,None]*f,axis=0))

    # Inward Duhamel propagator after the exact exponential weight has canceled.
    u = np.linspace(0,depth,steps+1)
    win = depth-u
    kernel = -np.expm1(-2*u[:,None]*abs_n)/(2*nz)
    kernel[:,cutoff] = u
    inc_pot = potential(curve,-u)
    field = np.empty((len(u),len(n)),complex)
    force = np.zeros_like(field)
    for j in range(len(u)):
        field[j] = -q*kernel[j]
        if j>1:
            field[j] -= (depth/steps)*np.sum(kernel[1:j][::-1]*force[1:j],axis=0)
        force[j] = multiplier({l:v[j:j+1] for l,v in inc_pot.items()},
                              n,win[j:j+1],field[j:j+1])[0]
    along = np.sum(field*np.exp(-win[:,None]*abs_n+1j*n*angle),axis=1)
    q0 = np.sum(q*np.exp(-depth*abs_n+1j*n*angle))
    ratios = np.r_[q0,-along[1:]/u[1:]]
    path = curve.f(mark*np.exp(-u))
    nodes = curve.f(np.exp(1j*model.directions(4096)))
    # Winding number at off-wall samples, independent of strip field.
    def winding(p):
        diff = nodes-p
        return round(np.sum(np.angle(np.roll(diff,-1)/diff))/(2*np.pi))
    labels = [winding(p) for p in path[1:]]
    assert labels[0]==1 and labels[-1]==0
    first_ext = next(i for i,inside in enumerate(labels,1) if not inside)
    min_ratio = np.min(abs(ratios[:first_ext+1]))
    print(f"m={m} radial={steps} cutoff={cutoff} depth={depth:.6f} "
          f"wall_q={q0:.7f} base_q={native_q:.7f} first_exterior={u[first_ext]:.6f} "
          f"min_abs_U_over_depth={min_ratio:.7f} endpoint_ratio={ratios[-1]:.7f}")
    return q0,ratios[-1],min_ratio


if __name__ == "__main__":
    results = [run(96,s,n) for s,n in [(48,240),(72,320),(96,400)]]
    assert all(x[2]>1 for x in results)
