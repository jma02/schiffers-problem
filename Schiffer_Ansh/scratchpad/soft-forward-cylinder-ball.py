"""Enclose the radius root from one physical complex forward value."""
from pathlib import Path
import contextlib
import io
import runpy

with contextlib.redirect_stdout(io.StringIO()):
    ball=runpy.run_path(str(Path(__file__).with_name('prolate-forward-waist-ball.py')))
arb=ball['arb']
H=ball['ratio']
left=arb('.12755453313626')
right=arb('.12755453313627')
def defect(x):
    return x.bessel_y(0)+H*x.bessel_j(0)
assert defect(left)<0 and defect(right)>0
print('forward phase ratio',H,'root bracket',left,right,
      'signed endpoint residuals',defect(left),defect(right))
