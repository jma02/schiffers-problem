"""Test the three first-fold paths against a uniform physical gradient error."""
import numpy as np
from numpy.polynomial import chebyshev as cheb
from cubic_all_angles_inward_sweep import fit,reflected
from critical_ray_transfer_majorant import majorant


def main():
    angles=2*np.pi*np.arange(512)/512
    outer,src,co=fit(448,angles)
    a,b,c=outer.harmonics
    roots=sorted(np.roots([2,0,-a,-2*b,-3*c]),key=abs,reverse=True)
    scores=[]
    level=[]
    for branch,delta in [(0,0),(0,.18),(0,-.18),(0,.32),(0,-.32),(1,0),(2,0)]:
        row=reflected(outer,src,co,angles,roots[branch],delta,degree=64)
        v,loss,ds=majorant(256,lambda s:np.ones(len(s)),critical=roots[branch],delta=delta,extended=True)
        # At each nonzero sampled depth compare the predicted modulus to its
        # cumulative absolute native-to-return error. Terminal derivative has
        # its own larger stability budget. v down to 1/256 also tests near-wall.
        native=abs(cheb.chebvander(2*v[1:]-1,len(row)-1)@row)
        tip=2*abs(cheb.chebval(1,cheb.chebder(row)))
        scores.append(np.minimum((native/loss[1:,None]).min(axis=0),tip/ds))
        level.append(np.min(native/v[1:,None],axis=0))
        combined=np.max(scores,axis=0)
        print("branch, offset; field and terminal slope gain; min acceptable G; combined G and axis",
              branch,delta,loss[-1],ds,scores[-1].min(),combined.min(),angles[combined.argmin()]/np.pi,
              "combined |U|/v",np.min(np.max(level,axis=0)),flush=True)


if __name__=="__main__":
    main()
