"""Find simple exterior zeros for individual angles with known complete uniqueness."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from pathlib import Path
import runpy
import numpy as np

here = Path(__file__).resolve().parent
scratch = next(p for p in here.parents if (p / "cubic-vortex-ring-search.py").is_file())
jet = runpy.run_path(str(scratch / "cubic-isolated-zero-fold-search.py"))
data = jet["bank"]()
table_step = .002
table = jet["pilot"].model.kernel(np.arange(1,80000)*table_step)

def zeros(alpha):
    k = 16
    radii = np.arange(2.55, 7.001, .025)
    theta = np.arange(-.72, .721, .008) + alpha
    grid = radii[:, None] * np.exp(1j*theta)
    z = grid.ravel()
    vals = []
    src, coefficients, modes = data
    charges = coefficients @ np.exp(-1j*modes*alpha)
    for start in range(0, z.size, 128):
        points=z[start:start+128]
        pos=k*abs(points[:,None]-src)/table_step-1
        idx=pos.astype(int)
        frac=pos-idx
        kernel=(1-frac)*table[idx]+frac*table[idx+1]
        vals.append(np.exp(1j*k*np.real(points*np.exp(-1j*alpha)))-kernel@charges)
    u = np.concatenate(vals).reshape(grid.shape)
    a,b,c,d = u[:-1,:-1], u[1:,:-1], u[1:,1:], u[:-1,1:]
    deg = sum(np.angle(t*np.conj(s)) for s,t in ((a,b),(b,c),(c,d),(d,a)))/(2*np.pi)
    hits = []
    for i,j in zip(*np.where(abs(deg)>.95)):
        q = complex((grid[i,j]+grid[i+1,j+1])/2)
        for _ in range(20):
            val,dx,dy = (v.item() for v in jet["at"](q, alpha, data, False)[:3])
            matrix = k*np.array([[dx.real,dy.real],[dx.imag,dy.imag]])
            if abs(val)<1e-13:
                break
            ds = np.linalg.solve(matrix,[val.real,val.imag])
            q -= complex(*ds)
        if abs(val)<1e-9 and abs(q)>2.525 and all(abs(p[0]-q)>1e-4 for p in hits):
            hits.append((q, np.linalg.det(matrix), np.linalg.svd(matrix, compute_uv=False)[-1]))
    return hits

def maxima():
    best=[]
    for phi in np.arange(18)*2*np.pi/18:
        for r in (2.62,2.85,3.2):
            q=r*np.exp(1j*phi)
            for _ in range(16):
                u,x,y,xx,xy,yy=(a.item() for a in jet["at"](q,0,data,False))
                grad=np.real(np.conj(u)*np.array([x,y]))
                hh=np.array([[abs(x)**2+(u.conjugate()*xx).real,
                              (x.conjugate()*y+u.conjugate()*xy).real],
                             [(x.conjugate()*y+u.conjugate()*xy).real,
                              abs(y)**2+(u.conjugate()*yy).real]])
                if np.linalg.norm(grad)<1e-11:
                    ev=np.linalg.eigvalsh(hh)
                    if ev[1]<-1e-5 and abs(q)>2.525 and all(abs(b[1]-q)>1e-4 for b in best):
                        best.append((-ev[1],q,abs(u),ev))
                    break
                try: step=np.linalg.solve(hh,grad)/16
                except np.linalg.LinAlgError: break
                q-=complex(*step)*min(1,.2/max(abs(step)))
                if abs(q)<2.53 or abs(q)>5: break
    return sorted(best,key=lambda b:-b[0])

if __name__=="__main__":
    for alpha in (0, np.pi/2, np.pi, -13*np.pi/64):
        hits = zeros(alpha)
        print("incidence", alpha, "roots", len(hits), flush=True)
        for sign in (-1,1):
            ranked=sorted((p for p in hits if p[1]*sign>0),key=lambda p:-p[2])
            if ranked: print(sign, ranked[0],flush=True)
    print("alpha zero native modulus maxima",maxima()[:4])
