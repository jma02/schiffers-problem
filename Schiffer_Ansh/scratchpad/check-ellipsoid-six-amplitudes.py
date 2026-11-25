"""Certify the six-direction static sensitivity near a round soft ellipsoid."""
from pathlib import Path
import os
import sys

try:
    from flint import arb, arb_mat, ctx
except ImportError:
    folder = Path(__file__).resolve().parent
    roots = (folder, *folder.parents)
    scratch = next(p for p in roots if (p / "gaussian-beam-nested-ovals.py").is_file())
    sys.path.insert(0, os.environ.get("SCHIFFER_FLINT", str(scratch.parent / ".publication/beam-validation-deps")))
    from flint import arb, arb_mat, ctx

ctx.prec = 128
h = 1/arb(2).sqrt()
directions = [(1,0,0), (0,1,0), (0,0,-1), (h,h,0), (h,0,h), (0,h,h)]
rows = []
for coordinates in directions:
    x,y,z = map(arb,coordinates)
    # H11,H22,H12,H13,H23 are free, H33=-H11-H22.
    rows.append([1,-arb(3)/5*z-(x*x-z*z)/6,-arb(3)/5*z-(y*y-z*z)/6,
                 -x*y/3,arb(3)/5*x-x*z/3,arb(3)/5*y-y*z/3])
det = arb_mat(rows).det()
print("determinant with one constant column:",det)
assert abs(det) > arb(".0001")
