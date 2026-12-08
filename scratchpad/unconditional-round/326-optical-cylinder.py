"""Exclude the three original-radius cylinders using tilted work and optical flux."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
C = import_module("326-contact-cylinder")
Iv, Cx, const = C.Iv, C.Cx, C.const


def point(z):
    return complex(C.mid(z.re),C.mid(z.im))


def check(row,shared=False):
    a = F(231,100) if shared else F(row["a"])
    frequency = F(201,200) if shared else C.kappa
    ratio = F(1,32) if shared else F(1)
    multiplier = F(1,16) if shared else F(87)
    _,f,g,d,gamma = C.data(row,a,frequency,ratio,clock=(8,1,9))
    b = a*C.tilt
    modes = C.w.trace.bessel_rows(a,C.end+1)
    H = [Cx(C.bound(j),C.bound(y)) for j,y in modes]
    scatter = C.moment.flat_column(row)
    scatter += [Cx(Iv(0))]*(len(H)-len(scatter))
    incident = [Cx(Iv(1)).timesi(n) for n in range(len(H))]
    def inverse(z,adjoint=False):
        if not shared:
            return z
        factor = const(F(9,65))
        if adjoint:
            return Cx(factor*(8*z.re+z.im),factor*(-z.re+8*z.im)/const(ratio))
        return Cx(factor*(8*z.re-z.im/const(ratio)),factor*(z.re+8*z.im/const(ratio)))
    def combined_gradient():
        ell = C.linear_term(f,g,d,gamma,b,ratio)
        return [ell[n] + inverse((2*scatter[n]+incident[n])/C.conj(H[n]),True)*const(multiplier)
                for n in range(C.end+1)]
    start = 6
    orders = np.arange(start-2,C.last_correction+3)
    off = np.diag(np.ones(len(orders)-1),1)
    h = np.kron(np.eye(len(orders))+float(b/2)*(off+off.T),np.eye(2))
    D = np.diag(np.repeat([C.mid(d[n]) for n in orders],2))
    r = float(ratio)
    G = block_diag(*[[[z.real,-z.imag/r],[r*z.imag,z.real]] for z in (point(gamma[n]) for n in orders)])
    A = h@D@h-(h@h@G+G.T@h@h)/2
    scale = float(multiplier)*(81/65 if shared else 1)
    A += block_diag(*[scale*np.diag([1,1/r**2])/abs(point(H[n]))**2 for n in orders])
    ell = combined_gradient()
    rhs = np.array([[C.mid(ell[n].re),C.mid(ell[n].im)] for n in range(start,C.last_correction+1)])
    candidate = -np.linalg.solve(A[4:-4,4:-4],rhs.ravel()).reshape(-1,2)/2
    optical = Iv(0)
    for n,(re,im) in enumerate(candidate,start):
        step = Cx(const(F(round(re*2**40),2**40)),const(F(round(im*2**40),2**40)))
        change = inverse(step)/H[n]
        optical += 2*(change.abs2()+(C.conj(2*scatter[n]+incident[n])*change).re)
        scatter[n] = scatter[n]+change
        f[n] = f[n]+step
        g[n] = g[n]+C.apply_rate(step,gamma[n],ratio)
    hf,hg = C.multiply(f,b),C.multiply(g,b)
    energy = const(multiplier)*optical
    for n in range(C.end+1):
        energy += (1 if n==0 else 2)*(d[n]*hf[n].abs2()-(C.conj(hf[n])*hg[n]).re)
    n0 = C.end+1
    p = C.w.trace.abs2_bounds(modes[start-1])[1]
    q = C.w.trace.abs2_bounds(modes[start])[0]
    assert a*a*p<q and 2*start-1>=a*a and 2*n0-1>20*a
    error = F(9,8) if shared else F(1)
    if shared:
        # The imaginary conormal is exactly 2/(pi*a*|H_n|^2).
        assert 1+2/(3*q*ratio) < error
        assert F(81,65)/ratio**2<36**2
    inverse_norm = 36 if shared else 1
    optical_tail = 2*(multiplier*inverse_norm)**2/n0/C.w.trace.abs2_bounds(modes[n0])[0]/(1-F(1,400))
    assert optical_tail < F(1,10**28)
    # The remote pressure is the incident plane. The transformed conormal has
    # size at most (n+error)/a, which gives the same work/gradient tail cutoff.
    assert (1+b)**2*(1+(3*(n0+1)+error-1)/(2*(n0-2)))<6
    energy -= const(F(1,10**28))
    floor = F(53,1000) if shared else F(13,200)
    assert F(float(energy.lo)) > floor
    ell = combined_gradient()
    low = sum(((1 if n==0 else 2)*ell[n].abs2()/(1+n) for n in range(start)),Iv(0))
    high = sum((2*ell[n].abs2()/n for n in range(start,C.end+1)),Iv(0))
    high += const(2*(F(1,10**28)+optical_tail))
    norm = 200 if shared else 310
    assert F(float(low.hi)) < norm**2 and F(float(high.hi)) < F(1,10**6)
    root_upper = F(231,200)
    assert root_upper**2 > 1+F(2,start)
    c = 1-error/start-(2*b+b*b)*(1+error/start)*root_upper
    assert c>F(1,4)
    x = a*frequency
    assert x*x/(2*start*(1-x*x/(4*start))) < 1
    for n in range(start):
        assert F(float(max(abs(d[n].lo),abs(d[n].hi))))<16*(1+n)
        rate = gamma[n]
        if shared:
            raw = max(abs(rate.re.lo),abs(rate.re.hi))
            skew = max(abs(rate.im.lo),abs(rate.im.hi))
            assert F(float(raw))+F(float(skew))/ratio < 48*(1+n)
        else:
            assert F(float(rate.absup()))<16*(1+n)
    delta = F(1,8192)
    bilinear,cross = (128,280) if shared else (64,140)
    result = floor-norm*delta-bilinear*delta**2-a*(F(1,1000)+cross*delta)**2/(4*c)
    margin = F(1,50) if shared else F(1,40)
    assert result>margin
    assert all((1+n)*C.w.trace.abs2_bounds(modes[n])[1] < 14**2 for n in range(start))
    print(f"Rim {a}, 11 coefficients, radius {delta}, negative of work plus {multiplier} times optical > {margin}.")


def optical_completion(row,shared=False,narrow_clock=False):
    a = F(231,100) if shared else F(row["a"])
    frequency = F(201,200) if shared else C.kappa
    ratio = F(1,32) if narrow_clock else (F(1,2) if shared else F(1))
    m = 7 if shared and not narrow_clock else 5
    cx,cy,divisor = (8,1,9) if narrow_clock else (3,5,8)
    a,f,g,d,gamma = C.data(row,a,frequency,ratio,clock=(cx,cy,divisor))
    b = a*C.tilt
    step_limit = F(1,54) if narrow_clock else (F(1,16384) if m==7 else F(1,32))
    modes = C.w.trace.bessel_rows(a,C.last_correction)
    h = [Cx(C.bound(j),C.bound(y)) for j,y in modes]
    original = C.moment.flat_column(row)+[Cx(Iv(0))]*(C.last_correction-16)
    optical = Iv(0)
    def transformed(z):
        return Cx((cx*z.re+cy*z.im)/divisor,const(ratio)*(-cy*z.re+cx*z.im)/divisor) if shared else z
    def inverse(z):
        scale = const(F(divisor,cx**2+cy**2))
        return Cx((cx*z.re-cy*z.im/const(ratio))*scale,
                  (cy*z.re+cx*z.im/const(ratio))*scale) if shared else z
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
        check(row,True)
        optical_completion(row)
        optical_completion(row,True)
        optical_completion(row,True,True)
