"""Exclude the three original-radius cylinders using tilted work and optical flux."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
C = import_module("326-contact-cylinder")
Iv, Cx, const = C.Iv, C.Cx, C.const
multiplier = 87


def point(z):
    return complex(C.mid(z.re),C.mid(z.im))


def check(row):
    a = F(row["a"])
    _,f,g,d,gamma = C.data(row,a,C.kappa,F(1))
    b = a*C.tilt
    modes = C.w.trace.bessel_rows(a,C.end+1)
    H = [Cx(C.bound(j),C.bound(y)) for j,y in modes]
    scatter = C.moment.flat_column(row)
    scatter += [Cx(Iv(0))]*(len(H)-len(scatter))
    incident = [Cx(Iv(1)).timesi(n) for n in range(len(H))]
    def combined_gradient():
        ell = C.linear_term(f,g,d,gamma,b,F(1))
        return [ell[n] + multiplier*(2*scatter[n]+incident[n])/C.conj(H[n])
                for n in range(C.end+1)]
    start = 6
    orders = np.arange(start-2,C.last_correction+3)
    off = np.diag(np.ones(len(orders)-1),1)
    h = np.eye(len(orders))+float(b/2)*(off+off.T)
    D = np.diag([C.mid(d[n]) for n in orders])
    G = np.diag([point(gamma[n]) for n in orders])
    A = h@D@h-(h@h@G+G.conj().T@h@h)/2
    A += np.diag([multiplier/abs(point(H[n]))**2 for n in orders])
    ell = combined_gradient()
    rhs = np.array([point(ell[n]) for n in range(start,C.last_correction+1)])
    candidate = -np.linalg.solve(A[2:-2,2:-2],rhs)/2
    optical = Iv(0)
    for n,z in enumerate(candidate,start):
        step = Cx(const(F(round(z.real*2**40),2**40)),const(F(round(z.imag*2**40),2**40)))
        change = step/H[n]
        optical += 2*(change.abs2()+(C.conj(2*scatter[n]+incident[n])*change).re)
        scatter[n] = scatter[n]+change
        f[n] = f[n]+step
        g[n] = g[n]+gamma[n]*step
    hf,hg = C.multiply(f,b),C.multiply(g,b)
    energy = multiplier*optical
    for n in range(C.end+1):
        energy += (1 if n==0 else 2)*(d[n]*hf[n].abs2()-(C.conj(hf[n])*hg[n]).re)
    # The work-only tail estimate is the one verified in the companion checker.
    # For the additional optical gradient use the positive Hankel recurrence.
    n0 = C.end+1
    p = C.w.trace.abs2_bounds(modes[start-1])[1]
    q = C.w.trace.abs2_bounds(modes[start])[0]
    assert a*a*p<q and 2*start-1>=a*a and 2*n0-1>20*a
    optical_tail = F(2*multiplier**2, n0)/C.w.trace.abs2_bounds(modes[n0])[0]/(1-F(1,400))
    assert optical_tail < F(1,10**28)
    energy -= const(F(1,10**28))
    assert F(float(energy.lo)) > F(13,200)
    ell = combined_gradient()
    low = sum(((1 if n==0 else 2)*ell[n].abs2()/(1+n) for n in range(start)),Iv(0))
    high = sum((2*ell[n].abs2()/n for n in range(start,C.end+1)),Iv(0))
    high += const(2*(F(1,10**28)+optical_tail))
    assert F(float(low.hi)) < 310**2 and F(float(high.hi)) < F(1,10**6)
    root_upper = F(231,200)
    assert root_upper**2 > 1+F(2,start)
    c = 1-F(1,start)-(2*b+b*b)*(1+F(1,start))*root_upper
    assert c>F(1,4)
    x = a*C.kappa
    assert x*x/(2*start*(1-x*x/(4*start))) < 1
    assert all(F(float(max(abs(d[n].lo),abs(d[n].hi))))<16*(1+n) and
               F(float(gamma[n].absup()))<16*(1+n) for n in range(start))
    delta = F(1,8192)
    result = F(13,200)-310*delta-64*delta**2-a*(F(1,1000)+140*delta)**2/(4*c)
    assert result>F(1,40)
    print(f"Rim {a}, 11 coefficients, radius {delta}, negative of work plus 87 times optical > 1/40.")


def optical_completion(row,shared=False):
    a = F(231,100) if shared else F(row["a"])
    frequency = F(201,200) if shared else C.kappa
    ratio = F(1,2) if shared else F(1)
    m = 7 if shared else 5
    a,f,g,d,gamma = C.data(row,a,frequency,ratio)
    b = a*C.tilt
    step_limit = F(1,16384) if shared else F(1,32)
    modes = C.w.trace.bessel_rows(a,C.last_correction)
    h = [Cx(C.bound(j),C.bound(y)) for j,y in modes]
    original = C.moment.flat_column(row)+[Cx(Iv(0))]*(C.last_correction-16)
    optical = Iv(0)
    def transformed(z):
        return Cx((3*z.re+5*z.im)/8,const(ratio)*(-5*z.re+3*z.im)/8) if shared else z
    def inverse(z):
        return Cx((3*z.re-5*z.im/const(ratio))*const(F(8,34)),
                  (5*z.re+3*z.im/const(ratio))*const(F(8,34))) if shared else z
    for n,v in enumerate(C.approximate_correction(f,g,d,gamma,b,m,ratio),m):
        incident = Cx(Iv(1)).timesi(n)
        change = inverse(v)/h[n]
        optical += 2*(change.abs2()+(C.conj(2*original[n]+incident)*change).re)
        original[n] = original[n]+change
        f[n] = f[n]+v
        g[n] = g[n]+C.apply_rate(v,gamma[n],ratio)
    incident = Cx(Iv(1)).timesi(m)
    slope = 2*(1+2*(C.conj(original[m])*incident).re)
    left = optical-const(step_limit)*slope+const(2*step_limit**2)
    right = optical+const(step_limit)*slope+const(2*step_limit**2)
    assert left.hi < 0 < right.lo
    hf,hg = C.multiply(f,b),C.multiply(g,b)
    energy = const(F(1,10**28))
    for n in range(C.end+1):
        energy += (1 if n==0 else 2)*(d[n]*hf[n].abs2()-(C.conj(hf[n])*hg[n]).re)
    direction = transformed(incident*h[m])
    ell = C.linear_term(f,g,d,gamma,b,ratio)[m]
    first = 2*(C.conj(direction)*ell).re
    diagonal = d[m]+const(b*b/4)*(d[m-1]+d[m+1])
    second = 2*(diagonal*direction.abs2()-
                const(1+b*b/2)*(C.conj(direction)*C.apply_rate(direction,gamma[m],ratio)).re)
    energy += const(step_limit)*Iv(max(-first.lo,first.hi))+const(step_limit**2)*Iv(max(0,second.hi))
    assert energy.hi < (-F(1,200) if shared else -1)
    print(f"Rim {a}, orders through {m-1} fixed exactly, positive work completion with exact optical flux.")


if __name__ == "__main__":
    C.w.wall.verify_constants()
    rows = json.loads(Path(__file__).with_name("323-native-columns.json").read_text())
    for row in rows:
        C.moment.source.check(row)
        C.verify(row,7)
        C.verify(row,8,True)
        check(row)
        optical_completion(row)
        optical_completion(row,True)
