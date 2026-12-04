"""Build frozen binary64 coefficients. Their verification is separate from their choice."""
import json
from pathlib import Path
import numpy as np
from trilobe_rayleigh_trial import hankel


def make_coefficients(degree=108, K=32):
    k=8.; n=np.arange(degree+1); z=np.arccos(-1); th=np.linspace(0,z,3*degree+1)
    base=hankel(np.array([k]),degree)[0]; cos=np.cos(th[:,None]*n)
    w=z*np.arange(K+1)/K
    rows=[]
    for phase in w:
        t=.06*(1+np.cos(phase)); r=1+t*np.cos(3*th)
        H=hankel(k*r,degree)/base
        A=H*cos*(1-t)**n
        c=np.linalg.lstsq(A,-np.exp(1j*k*r*np.cos(th)),rcond=1e-15)[0]
        rows.append(c)
    D=np.cos(np.outer(np.arange(K+1),w)); D[:,[0,-1]]*=.5; D[[0,-1]]*=.5
    co=(2/K)*(D@np.array(rows));
    # Certified function uses exact rational binary64 entries, including the intentional zero tail.
    co[abs(co)<2.e-14]=0
    obj={'degree':degree,'modes':K,'real':[[x.hex() for x in row] for row in co.real], 'imag':[[x.hex() for x in row] for row in co.imag]}
    Path(__file__).with_name('trilobe-pressure-coeffs.json').write_text(json.dumps(obj,separators=(',',':')))
    test=np.linspace(0,z,801); test_cos=np.cos(test[:,None]*n)
    max_res=0.;qmin=1e6
    for phase in np.linspace(0,z,102):
        t=.06*(1+np.cos(phase)); r=1+t*np.cos(3*test); H=hankel(k*r,degree+1)
        amp=(np.cos(np.arange(K+1)*phase)@co)*(1-t)**n/base
        plane=np.exp(1j*k*r*np.cos(test));scat=(H[:,:-1]*test_cos)@amp
        radial=1j*k*np.cos(test)*plane+((n*H[:,:-1]/r[:,None]-k*H[:,1:])*test_cos)@amp
        max_res=max(max_res,abs(plane+scat).max());qmin=min(qmin,abs(radial).min())
    print('max residual',max_res,'min radial derivative',qmin,'sum |Cheb coefs|',sum(abs(co).flat))


if __name__=='__main__':
    make_coefficients()
