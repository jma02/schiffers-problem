"""Exploratory five-cut Dirichlet spectrum at the eleventh ellipse resonance."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def eigenvalues(c,direction,h=.0075):
    x=np.arange(-1+h,1,h)
    y=np.arange(-.5+h,.5,h)
    X,Y=np.meshgrid(x,y,indexing='ij')
    branch=c*np.sqrt(1+Y**2/(.75-c**2))
    keep=(X*X+4*Y*Y<1)&(direction*(X-branch)>0)
    idx=np.full(keep.shape,-1,dtype=int)
    n=keep.sum(); idx[keep]=np.arange(n)
    row=np.arange(n); col=np.arange(n); val=np.full(n,4.)
    for p,q in [(idx[:-1],idx[1:]),(idx[:,:-1],idx[:,1:])]:
        valid=(p>=0)&(q>=0); a,b=p[valid],q[valid]
        row=np.r_[row,a,b]; col=np.r_[col,b,a]; val=np.r_[val,-np.ones(2*a.size)]
    mat=coo_matrix((val,(row,col)),shape=(n,n)).tocsc()/h**2
    return np.sqrt(np.sort(eigsh(mat, k=13, sigma=0.,return_eigenvectors=False)))


if __name__=='__main__':
    for c in (0,.305,.612):
        for s in (-1,1):
            a=eigenvalues(c,s)
            print(c,s,np.round(a[:12],3))
