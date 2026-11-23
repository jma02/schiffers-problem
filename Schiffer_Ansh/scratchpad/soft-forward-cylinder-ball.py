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

# Optional all-axis refinement from the intensity second moment.
hh=ball['hh']
S=ball['S']
# Uniform far-field tail of the degree-15 expansion.
import math
tail=2*arb(1)/(math.factorial(len(hh))**2)/(1-arb(1)/(len(hh)+1)**2)
second=arb(0)
for l in range(len(hh)+1):
    a=(l*hh[l-1] if l else 0)+((l+1)*hh[l+1] if l+1<len(hh) else 0)
    second+=4*arb.pi()*abs(a)**2/(2*l+1)
err=4*arb.pi()*tail*(2*sum((2*n+1)*abs(v) for n,v in enumerate(hh))+tail)
second+=arb(0,err)
perp=(S-second)/2
moment_ratio=min(second.lower(),perp.lower())/S
gain=-(1-moment_ratio).log()/arb.pi()
lo=arb('.127'); hi=arb('.5')
for _ in range(66):
    mid=(lo+hi)/2
    v=mid.bessel_y(0)+(H-gain)*mid.bessel_j(0)
    if v<0: lo=mid
    elif v>0: hi=mid
    else: break
print('moment minimum',moment_ratio,'forward-phase increment',gain,
      'improved all-pose root',lo,hi)
