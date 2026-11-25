"""Certify the unfiltered 96-receiver original beam on the cutoff annulus."""

from pathlib import Path
import sys
from math import factorial

if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
else:
    for parent in Path(__file__).resolve().parents:
        bundled = parent/".publication"/"beam-validation-deps"
        if bundled.is_dir():
            sys.path.insert(0, str(bundled))
            break
from flint import acb, arb, ctx

ctx.prec = 112
pi = arb.pi()
k = 16
c = acb(arb(".10"), arb("-.57"))
r0, R = arb(".8"), arb("1.05")
width = R-r0


def cis(t):
    return acb(0,t).exp()


def curve(t):
    p = 2*cis(t)
    normal = p
    for j,(a,b) in enumerate([(".32",".22"),(".16",".85"),(".045","-.41")],1):
        e = arb(a)*cis(arb(b)-j*t)
        p += e
        normal -= j*e
    return p, normal


def certify_pressure():
    # Independent interval integration for B_D(c), the whole-disk clearance,
    # and the pointwise pressure comparison at every possible star center.
    count = 4096
    A2, J = arb(0), arb(0)
    for j in range(count):
        t = arb((2*j+1)*pi/count, (pi/count).upper())
        z,n = curve(t)
        x = z-c
        speed = abs(n)
        hds = (n.conjugate()*x).real
        assert hds > arb("1.08")*speed
        assert abs(x)>R
        A2 += (arb(1)/4 + k*k*(x.real-abs(x))**2)*speed**2/hds
        J += n.real*(x.real-abs(x))
    A2 *= 2*pi/count
    J *= 2*pi/count
    budget = A2.sqrt() + (A2-2*k*k*J).sqrt()
    assert budget<180
    return budget.upper()


def force_integral():
    Nr, Na = 88, 144
    omega = [cis(2*pi*j/96) for j in range(96)]
    w = [(36*(o.real-1)).exp() for o in omega]
    normalizer = sum(w)
    focus = curve(arb("2.12"))[0]
    base = [wj/normalizer*cis(-k*((c-focus)*o.conjugate()).real)
            for wj,o in zip(w,omega)]
    # Chebyshev integration from the positive cosine rule. Opposite radials
    # have the same cosine and are folded into one node, including endpoints.
    radials = []
    for j in range(Nr//2+1):
        t = 2*pi*j/Nr
        x = t.cos()
        v = (1+x)/2
        r = r0+width*v
        dp = 6*v*(v-1)/width
        lap = 6*(2*v-1)/width**2 + dp/r
        W = 1+sum(2*(u*t).cos()/(1-u*u) for u in range(2,Nr//2,2))
        W = W/Nr*(1 if j in (0,Nr//2) else 2)
        assert W>0
        radials.append((r,dp,lap,W))
    total = arb(0)
    for i in range(Na):
        direction = cis(2*pi*i/Na)
        lag = [k*(direction*o.conjugate()).real for o in omega]
        for r,dp,lap,W in radials:
            f = sum(wj*cis(-r*b)*(lap-acb(0,2*dp*b)) for wj,b in zip(base,lag))
            total += W*r*abs(f)**2
    # Integrand r FF#, holomorphic strips of width 1/2 in theta and one
    # in radial Chebyshev angle. Real quadrature parameters in the other slot.
    # Positive rules are exact on trig modes |m|<Na or scalar Chebyshev
    # degrees <=Nr/2-1. Truncation plus integration errors <= twice the tail.
    radial_error = 4*arb(10)**10*(-arb(Nr//2)).exp()/(1-(-arb(1)).exp())
    angle_error = 2*arb(10)**14/((arb(Na)/2).exp()-1)
    exact_upper = 2*pi*width*(total/Na+radial_error+angle_error)
    assert exact_upper.sqrt() < arb("2.075")
    return exact_upper.sqrt().upper()


def unconditional_budget(continuous=False):
    # Separate the actual cylindrical expansion, keeping both signs and all
    # discrete angular aliases in the high part.
    nodecount=256 if continuous else 96
    om = [cis(2*pi*j/nodecount) for j in range(nodecount)]
    raw = [(36*(o.real-1)).exp() for o in om]
    focus = curve(arb("2.12"))[0]
    norm=sum(raw)
    base = [w/norm*cis(k*((focus-c)*o.conjugate()).real) for w,o in zip(raw,om)]
    beta = {m:sum(v*o.conjugate()**m for v,o in zip(base,om))
            for m in range(-45,46)}
    if continuous:
        amp=(36*(arb(1).cosh()-1)+k*abs(focus-c)*arb(1).sinh()+45).exp()
        norm_lower=(-arb(1)/2).exp()/(6*pi)
        delta=4*amp/((arb(nodecount).exp()-1)*norm_lower)
        assert delta<arb("1e-58")
    else:
        delta=arb(0)
    beta_abs={m:abs(v).upper()+delta for m,v in beta.items()}
    low = sum(beta_abs[m]**2 for m in range(-21,22)).sqrt()
    assert low<arb(".465")

    # In the unit cutoff annulus the high part of the incident plane's regular
    # expansion has factorially small first derivatives and values.
    def tail(x,l):
        return arb(x)**l/factorial(l)/(1-arb(x)/(l+1))
    volume = (pi*(1-r0*r0)).sqrt()
    fplane = volume*(160*2*tail(8,31)+15*32*tail(8,30))
    mult = (2*arb("1.8")**2+arb(1)/(4*k*k)).sqrt()
    scatter = arb(61).sqrt()+arb(1)/2*(2*mult/k).sqrt()*fplane
    assert scatter<arb("7.82")

    # Cubic cutoff on [.8,.875]. Positive integer-order J_l increases from
    # zero up to argument 14 for l>=21, so endpoint hulls enclose each panel.
    last = 45
    right=arb(".875")
    width=right-r0
    count=192
    joint=arb(0)
    leftJ = [(k*r0).bessel_j(m) for m in range(21,last+2)]
    for i in range(count):
        rx=r0+width*(i+1)/count
        rightJ=[(k*rx).bessel_j(m) for m in range(21,last+2)]
        Jv={m:leftJ[m-21].union(rightJ[m-21]) for m in range(21,last+2)}
        u=(arb(i)/count).union(arb(i+1)/count)
        r=r0+width*u
        dp=6*u*(u-1)/width
        lap=6*(2*u-1)/width**2+dp/r
        at=arb(0)
        for m in range(22,last+1):
            val=lap*Jv[m]+k*dp*(Jv[m-1]-Jv[m+1])
            at+=(beta_abs[m]**2+beta_abs[-m]**2)*abs(val).upper()**2
        joint+=r.upper()*at*width/count
        leftJ=rightJ
    # For |m|>=46, |beta_m|<=1. The two sums of squares are bounded by
    # twice the squared sum of the absolute real-axis Bessel majorants.
    assert 6/width**2+arb("1.5")/(width*r0)<1100
    assert k*arb("1.5")/width<321
    tail_force=1100*tail(7,46)+2*321*tail(7,45)
    joint += (right**2-r0**2)*tail_force**2
    high=(2*pi*joint).sqrt()
    assert high<arb(".04")
    total=4*scatter*low+140*high
    print("Full-plane outgoing coefficient norm, low beam coefficient norm, high annulus force",
          scatter.upper(),low.upper(),high.upper(),flush=True)
    print("Unconditional scalar-only upper (%s)" %
          ("continuous Gaussian" if continuous else "original 96 receivers"),
          total.upper(),flush=True)
    assert total<20


if __name__ == "__main__":
    p = certify_pressure()
    print("Outer pressure norm upper",p,flush=True)
    force=force_integral()
    l2 = p*(1+arb(".8")/arb("1.08")).sqrt()/(arb(2).sqrt()*k)
    print("Cutoff-force annulus L2 upper",force,flush=True)
    print("Conditional shell field L2 and unfiltered buried observable uppers",
          l2,l2*force,flush=True)
    assert l2*force<arb("22")
    unconditional_budget()
    unconditional_budget(continuous=True)
