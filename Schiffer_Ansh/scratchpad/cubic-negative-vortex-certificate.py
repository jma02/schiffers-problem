"""A simple negative-index physical zero for the uniquely recovered native cubic."""
from pathlib import Path
import hashlib
import runpy
import numpy as np

scratch = next(p for p in Path(__file__).resolve().parents if (p/"certify-cubic-exterior-network.py").is_file())
tools = runpy.run_path(str(scratch/"certify-cubic-exterior-network.py"))
arb, acb, dyadic = (tools[key] for key in ("arb","acb","from_dyadic"))
tools["ctx"].prec = 192
bank_path = next(p for p in (scratch/"cubic-incidence-mfs448.npz",
                             scratch/".worktrees/radiation/cubic-incidence-mfs448.npz") if p.is_file())
assert hashlib.sha256(bank_path.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
bank=np.load(bank_path)
ii, k = acb(0,1), 16
center=acb(arb("2.961832933996874"),arb(".17170422356676623"))
rho=arb(".000003")
plane=(ii*k*center.real).exp()
jet=[plane,ii*k*plane,acb(0),-k*k*plane,acb(0),acb(0)]
mass=arb(0)
charges=[]
for src,row in zip(bank["sources"],bank["coefficients"]):
    # The incident azimuth is exactly zero.
    charge=sum(dyadic(value) for value in row)
    mass+=abs(charge)
    charges.append(charge)
    delta=center-dyadic(src)
    r=abs(delta)
    x,y=delta.real/r,delta.imag/r
    t=k*r
    g=acb(-t.bessel_y(0),t.bessel_j(0))/4
    gp=acb(t.bessel_y(1),-t.bessel_j(1))/4
    split=-g-2*gp/t
    row_jet=(g,k*x*gp,k*y*gp,k*k*(gp/t+x*x*split),
             k*k*x*y*split,k*k*(gp/t+y*y*split))
    jet=[a-charge*b for a,b in zip(jet,row_jet)]
u,x,y,xx,xy,yy=jet
det=(x.conjugate()*y).imag
sigma=-det/(abs(x)**2+abs(y)**2).sqrt()
hessian=abs(xx)+2*abs(xy)+abs(yy)
assert det < 0 and sigma > arb(".00055")

# A unit-wavelength Taylor circle can be used anywhere in the tiny test ball.
assert k*(abs(center)-rho-2/k-arb("2.525"))>5
for n in (0,1):
    assert abs(acb(arb(5).bessel_j(n),arb(5).bessel_y(n)))<arb(".4")
fund=arb(".1")
length=2*arb.pi()*arb("2.775")
operator=arb("2.525")*k*fund+(arb(".5")+k*arb("2.525"))*fund
outside_error=2*length/arb("1.5")*operator*arb("3.403e-12")
j1,j3=arb(1).bessel_j(1),arb(1).bessel_j(3)
third=k**3*(1+fund*mass)*(3/(4*j1)+1/(4*j3))
remainder=abs(u)+outside_error+hessian*rho**2/2+third*rho**3/6
gradient_change=hessian*rho+arb("4.5")*third*rho**2/2+2*k*outside_error/(arb.pi()*j1)
assert remainder<rho*sigma and gradient_change<sigma
print("center modulus, signed Jacobian, singular lower, Hessian bound",
      *(float(v) for v in (abs(u),det,sigma,hessian)))
print("native value error, boundary error, linear margin, Jacobian variation",
      *(float(v) for v in (outside_error,remainder,rho*sigma,gradient_change)))

# A genuine local maximum of the unweighted native modulus in the r<2.7 enclosure.
center=acb(arb("-2.3632601728291474"),arb("-1.1590772777695333"))
rho=arb(".0008")
order=8
plane=(ii*k*center.real).exp()
coef={n:plane*ii**abs(n) for n in range(-order,order+1)}
for site,charge in zip(bank["sources"],charges):
    rel=dyadic(site)-center
    dist=abs(rel)
    assert k*dist>4
    unit=rel/dist
    for n in range(order+1):
        t=k*dist
        field=acb(-t.bessel_y(n),t.bessel_j(n))*charge/4
        coef[n]-=field*unit.conjugate()**n
        if n: coef[-n]-=field*unit**n
center_value=coef[0]
coef={n:v*(k*rho).bessel_j(abs(n)) for n,v in coef.items()}
assert k*(abs(center)-rho-arb("2.525"))>arb("1.5")
for n in (0,1):
    assert abs(acb(arb("1.5").bessel_j(n),arb("1.5").bessel_y(n)))<1
native_error=2*length/arb("1.5")*(arb("2.525")*k+arb(".5")+k*arb("2.525"))/4*arb("3.403e-12")
# On the larger radius-1/k circle, every free kernel has argument >=3.
assert abs(acb(arb(3).bessel_j(0),arb(3).bessel_y(0)))<1
tail=4*(1+mass/4)*(k*rho)**(order+1)/(1-k*rho)
intensity={l:sum(a*b.conjugate() for n,a in coef.items() for m,b in coef.items() if n-m==l)
           for l in range(-2*order,2*order+1)}
nodes=1024
upper=arb(0)
for j in range(nodes):
    unit=(ii*(2*arb.pi()*j/nodes)).exp()
    sample=sum(a*unit**n for n,a in intensity.items()).real
    upper=upper.max(sample)
upper+=sum(n*n*abs(v) for n,v in intensity.items())*(2*arb.pi()/nodes)**2/8
true_upper=upper.sqrt()+tail+native_error
true_center=abs(center_value)-native_error
assert true_upper<true_center and abs(center)+rho<arb("2.7")
print("native center modulus minus upper bound on whole circle",float(true_center-true_upper))
