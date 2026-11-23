"""Uniform radial error for the cubic's native field and 100-mode exterior bank.

This independent propagation uses the published extraction error per mode
(6.25e-10 summed over incidence), the observed discarded coefficient l1 sum
(3.68e-7), and the width-1/8 strip bound 400000. An end-to-end reproduction
must check the 3.68e-7 tail against the actual frozen source bank.

The derivative recurrence and Nicholson radial monotonicity give the gains
below at every r>=2.7. For m>=321, Nicholson order monotonicity and the
three-term recurrence also bound the gain by m/2.7+16. The native/MFS
gradient error is <3.197e-6 through r=4. For r>=4, the circular derivative
formula on a real disk of radius 1/16 bounds it by
32/(pi*J1(1))*4.57e-9 < 1.1e-7. The calculation bounds the raw spatial
derivative, before any incident demodulation or coordinate change.
"""

from pathlib import Path
import sys
for p in Path(__file__).resolve().parents:
    q=p/".publication"/"beam-validation-deps"
    if q.is_dir():
        sys.path.insert(0,str(q))
        break
from flint import arb, acb, ctx

ctx.prec=360
x=arb("43.2")
r=arb("2.7")
h=[abs(acb(x.bessel_j(m),x.bessel_y(m))) for m in range(322)]
gain=[8*(h[abs(m-1)]+h[m+1])/h[m] for m in range(321)]
s=gain[0]+2*sum(gain[1:])
c=max(gain[101:])
q=(-arb(1)/8).exp()
high=2*400000*q**321*((321/r+16)/(1-q)+q/(r*(1-q)**2))
err=s*arb("6.25e-10")+c*arb("3.68e-7")+high+arb("3.197e-6")
print("sum and maximum retained propagation factors", float(s.upper()),float(c.upper()))
print("analytic derivative tail",float(high.upper()))
print("physical radial derivative error",float(err.upper()))
assert err<arb("0.0000715")
