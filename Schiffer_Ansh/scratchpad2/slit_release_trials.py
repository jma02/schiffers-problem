"""Exploratory finite Rayleigh space for the straight diameter barrier."""
from flint import arb
import numpy as np
from numpy.polynomial.legendre import leggauss


def qmatrix(a, k, roots, m_list, powers):
    nroots=len(roots)
    extra=[(m,p) for m in m_list for p in powers]
    mat=np.zeros((nroots+len(extra), nroots+len(extra)))
    t,w=leggauss(42)
    t=(t+1)/2; w=w*(1-a)/2; r=a+(1-a)*t
    H=[t**p*(1-t) for m,p in extra]
    Hp=[(p*t**(p-1)*(1-t)-t**p)/(1-a) for m,p in extra]
    for ii,(m,p) in enumerate(extra):
        for jj,(l,z) in enumerate(extra):
            if m==l:
                mat[nroots+ii,nroots+jj]=np.pi*sum(w*(r*Hp[ii]*Hp[jj]+(m*m/r-k*k*r)*H[ii]*H[jj]))
    for i,(n,z) in enumerate(roots):
        J=np.array([float(arb(x*z).bessel_j(n)) for x in r])
        mat[i,i]=(z*z-k*k)*np.pi/2*float(arb(z).bessel_j(n+1))**2
        for j,(m,p) in enumerate(extra):
            overlap=4*n/(n*n-m*m)
            v=(z*z-k*k)*overlap*sum(w*r*J*H[j])-4*n*sum(w*J*H[j]/r)
            mat[i,nroots+j]=mat[nroots+j,i]=v
    return mat


if __name__=='__main__':
    roots=[(2,5.135622301840683),(4,7.588342434503804),(2,8.4172441404),(4,11.06470949),(6,9.93610952)]
    for a in [.66,.68,.70,.71,.72,.73,.74,.75]:
        for ms in [(1,3),(1,3,5),(1,3,5,7),(1,3,5,7,9)]:
            mat=qmatrix(a,7.5357,roots,ms,(1,2))
            print(a, ms[-1], np.linalg.eigvalsh(mat)[:2])
