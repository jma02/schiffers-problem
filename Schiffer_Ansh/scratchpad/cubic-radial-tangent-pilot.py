"""Search for a radial tangency of the physical forward column at k=16."""

import importlib.util
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("model", HERE / "cubic-oval-angular-sensitivity.py")
model = importlib.util.module_from_spec(spec)
spec.loader.exec_module(model)
bank = next(p for p in (HERE / "cubic-incidence-mfs448.npz",
                        HERE.parent / "radiation" / "cubic-incidence-mfs448.npz",
                        model.SCRATCH / "cubic-incidence-mfs448.npz") if p.is_file())


def modal_bank(degree, alpha_count):
    data = np.load(bank)
    angles = np.exp(2j * np.pi * np.arange(2048) / 2048)
    sample = model.near_scatter(2.7 * angles, data["sources"], data["coefficients"])
    modes = np.arange(-degree, degree + 1)
    coeff = np.fft.fft(sample, axis=0)[modes % len(angles)] / len(angles)
    angular = np.zeros((len(modes), alpha_count), complex)
    angular[np.arange(len(modes))[:, None], (modes[:, None] - data["modes"]) % alpha_count] = coeff
    angular = np.fft.ifft(angular, axis=1) * alpha_count
    return modes, angular


def local_fit(seed, weight):
    import runpy
    if not hasattr(local_fit, "at"):
        native = runpy.run_path(str(model.SCRATCH/"cubic-isolated-zero-fold-search.py"))
        local_fit.at = native["at"]
        local_fit.data = native["bank"]()

    def residual(q):
        r,beta,alpha = q
        e = np.exp(1j*(alpha+beta))
        cs,sn = np.cos(beta),np.sin(beta)
        e1,e2 = e.real,e.imag
        k=16
        z=r*e
        u,x,y,xx,xy,yy,ua,xa,ya = [g.item() for g in local_fit.at(z,alpha,local_fit.data)]
        x,y,xx,xy,yy,xa,ya = k*x,k*y,k*k*xx,k*k*xy,k*k*yy,k*xa,k*ya
        ur,ut = e1*x+e2*y, -e2*x+e1*y
        urr = e1*e1*xx+2*e1*e2*xy+e2*e2*yy
        urt = e1*e2*(yy-xx)+(e1*e1-e2*e2)*xy
        j1=np.array([ur,r*ut,r*ut+ua])
        der=ur-1j*k*cs*u
        j2=np.array([urr,ut+r*urt+1j*k*sn*u,ut+r*urt+e1*xa+e2*ya])-1j*k*cs*j1
        carrier=np.exp(-1j*k*r*cs)
        phasegrad=1j*k*np.array([cs,-r*sn,0])
        values=carrier*np.array([u,weight*der])
        jacobian=carrier*np.array([j1-u*phasegrad,weight*(j2-der*phasegrad)])
        return np.r_[values.real,values.imag], np.r_[jacobian.real,jacobian.imag]

    x=np.array(seed)
    v,j = residual(x)
    for _ in range(35):
        update=np.linalg.lstsq(j,-v,rcond=1e-10)[0]
        update *= min(1., 1/max(np.max(abs(update)/[.25,.05,.15]),1.))
        if np.max(abs(update))<2e-10: break
        for attempt in range(8):
            cand=x+update/(2**attempt)
            cand[0]=np.clip(cand[0],2.7,6.65)
            nv,nj=residual(cand)
            if np.dot(nv,nv)<np.dot(v,v):
                x,v,j=cand,nv,nj
                break
        else: break
    return np.linalg.norm(v),x[0],x[0]*np.sin(x[1]),x[2]%(2*np.pi)


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--angles", type=int, default=256)
    parser.add_argument("--pcount", type=int, default=241)
    parser.add_argument("--rcount", type=int, default=81)
    parser.add_argument("--weight", type=float, default=.5)
    parser.add_argument("--optimize", action="store_true")
    args = parser.parse_args()
    modes, coeff = modal_bank(112, args.angles)
    radii = np.linspace(2.7, 6.65, args.rcount)
    h = model.m.hankels(radii, 113)
    im = abs(modes)
    transverse = np.linspace(-2.1, 2.1, args.pcount)
    results = []
    seeds = []
    for j, r in enumerate(radii):
        phi = np.arcsin(transverse/r)
        cosphi = np.cos(phi)
        matrix = np.exp(1j*(phi[:, None]*modes-16*r*cosphi[:, None])) / h[0, im]
        value = (matrix*h[j, im]) @ coeff
        hr = (im/r*h[j, im] - 16*h[j, im+1])
        derivative = (matrix*hr) @ coeff - 16j*cosphi[:, None]*value
        # Differentiate along a physical ray of fixed bearing, even though p
        # is a convenient sampling coordinate on this particular polar ring.
        score = np.maximum(abs(1-value), args.weight*abs(derivative))
        flat = np.argmin(score)
        ip, ia = np.unravel_index(flat, score.shape)
        results.append((float(score[ip, ia]),r,transverse[ip],2*np.pi*ia/args.angles,
                        abs(1-value[ip,ia]),abs(derivative[ip,ia])))
        if args.optimize:
            for astep in range(8):
                sub=score[:,astep*args.angles//8:(astep+1)*args.angles//8]
                ip,ia = np.unravel_index(np.argmin(sub),sub.shape)
                seeds.append((sub[ip,ia],r,phi[ip],2*np.pi*(ia+astep*args.angles//8)/args.angles))
    for band in [(2.7,3), (3,3.5), (3.5,4), (4,4.5), (4.5,5.5), (5.5,6.65001)]:
        subset = [x for x in results if band[0] <= x[1] < band[1]]
        print("band",band, "sampled minimum, r, p, alpha, |U/I|, |radial derivative|",
              tuple(round(float(y), 10) for y in min(subset)),flush=True)
    if args.optimize:
        accepted=[]
        for _,r,ph,al in sorted(seeds):
            if any(abs(r-r1)<.17 and abs(ph-ph1)<.05 and abs(al-al1)<.065 for r1,ph1,al1 in accepted):
                continue
            accepted.append((r,ph,al))
        fits=[local_fit(seed,args.weight) for seed in accepted[:40]]
        unique=[]
        for fit in sorted(fits):
            if not any(max(abs(np.array(fit[1:])-other[1:]))<3e-4 for other in unique):
                unique.append(fit)
        for fit in unique[:10]:
            print("off-grid residual,r,p,alpha", tuple(round(float(y),12) for y in fit),flush=True)


if __name__=="__main__":
    main()
