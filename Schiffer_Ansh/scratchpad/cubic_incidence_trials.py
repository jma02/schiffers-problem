"""Generate dyadic Riemann transfer polynomials for three cubic fold paths."""
from pathlib import Path
import hashlib
import sys
import numpy as np
from cubic_all_angles_inward_sweep import m,reflected


def main():
    source=Path(sys.argv[1])
    dest=Path(sys.argv[2])
    data=np.load(source)
    outer,_=m.geometry(16)
    a,b,c=outer.harmonics
    root=max(np.roots([2,0,-a,-2*b,-3*c]),key=abs)
    rows=[reflected(outer,data['sources'],data['coefficients'],data['modes'],
                    root,delta,degree=48,modal=True,all_axes=True)
          for delta in (0,.18,-.18)]
    print("max all-mode last 4 Cheb coefficient l1 per path",
          [np.sum(abs(v[:,-4:,:]),axis=(1,2)).max() for v in rows])
    np.savez_compressed(dest,coefficients=np.asarray(rows),
                        modes=data['modes'],source_sha256=hashlib.sha256(source.read_bytes()).hexdigest())


if __name__=="__main__":
    main()
