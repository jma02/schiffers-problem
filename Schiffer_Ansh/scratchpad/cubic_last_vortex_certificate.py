"""Certify a positive physical vortex beyond r=6.61949 for one exact incidence."""

import hashlib
from pathlib import Path
import runpy

import numpy as np


scratch = next(p for p in Path(__file__).resolve().parents if (p / "certify-cubic-exterior-network.py").exists())
verified = runpy.run_path(str(scratch / "certify-cubic-exterior-network.py"))
arb, acb = verified["arb"], verified["acb"]
verified["ctx"].prec = 192
ii, pi, K = acb(0, 1), arb.pi(), 16
source_path = next(p for p in (scratch/"cubic-incidence-mfs448.npz",
                               scratch/".worktrees/radiation/cubic-incidence-mfs448.npz") if p.exists())
assert hashlib.sha256(source_path.read_bytes()).hexdigest() == "72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
bank = np.load(source_path)
alpha = arb("5.051316912178888")
center = acb(arb("2.11301085"), arb("-6.27319523"))
rho = arb("0.000004")
unit = (ii*alpha).exp()
plane = (ii*K*(center*unit.conjugate()).real).exp()
modes = [(ii*(-int(l))*alpha).exp() for l in bank["modes"]]
dyadic = verified["from_dyadic"]
out = [plane, ii*K*unit.real*plane, ii*K*unit.imag*plane,
       -K*K*unit.real**2*plane, -K*K*unit.real*unit.imag*plane,
       -K*K*unit.imag**2*plane]
mass = arb(0)
for z, row in zip(bank["sources"], bank["coefficients"]):
    charge = sum(dyadic(c)*phase for c,phase in zip(row,modes))
    mass += abs(charge)
    rel = center - dyadic(z)
    r = abs(rel)
    assert r-rho-2/K > arb("3.75")
    x, y = rel.real/r, rel.imag/r
    s = K*r
    g = acb(-s.bessel_y(0), s.bessel_j(0))/4
    gp = acb(s.bessel_y(1), -s.bessel_j(1))/4
    delta = -g-2*gp/s
    jet = [g,K*x*gp,K*y*gp,K*K*(gp/s+x*x*delta),
           K*K*x*y*delta,K*K*(gp/s+y*y*delta)]
    out = [v-charge*b for v,b in zip(out,jet)]
u, x, y, xx, xy, yy = out
det = (x.conjugate()*y).imag
sigma = det/(abs(x)**2+abs(y)**2).sqrt()
hessian = abs(xx)+2*abs(xy)+abs(yy)
assert det > 0 and sigma > arb(".004")

# Sharp wall-to-exterior estimate from the audited star-shaped multiplier,
# max |H_0|,|H_1| <= .2 by Nicholson monotonicity whenever z>=60.
assert abs(center)-rho-2/K-arb("2.525") > arb("3.75")
for n in (0,1):
    assert abs(acb(arb(60).bessel_j(n),arb(60).bessel_y(n))) < arb(".2")
wall_length = 2*pi*arb("2.775")
fund = arb(".05")
operator = arb("2.525")*K*fund+(arb(".5")+K*arb("2.525"))*fund
outside_error = 2*wall_length/arb("1.5")*operator*arb("3.309e-11")
assert outside_error < arb("4e-9")
# At any point of the ball the compensated trial is not needed:
# its raw total is bounded by 1+.05*charge mass in the surrounding circle.
j1,j3 = arb(1).bessel_j(1),arb(1).bessel_j(3)
directional_third = K**3*(1+fund*mass)*(3/(4*j1)+1/(4*j3))
trilinear_third = arb("4.5")*directional_third
physical_gradient_error = 2*K/(pi*j1)*outside_error
remainder = (abs(u)+outside_error+hessian*rho**2/2+directional_third*rho**3/6)
gradient_change = hessian*rho+trilinear_third*rho**2/2+physical_gradient_error
assert remainder < sigma*rho
assert gradient_change < sigma
assert abs(center)-rho > arb("6.619495")
print("center radius and native charge l1",float(abs(center)),float(mass))
print("center modulus, signed determinant, singular lower, Hessian upper",
      *(float(t) for t in (abs(u),det,sigma,hessian)))
print("third directional/multilinear, uniform native error, gradient error",
      *(float(t) for t in (directional_third,trilinear_third,outside_error,physical_gradient_error)))
print("boundary homotopy remainder vs linear lower",float(remainder),float(sigma*rho))
print("gradient variation vs singular lower",float(gradient_change),float(sigma))
