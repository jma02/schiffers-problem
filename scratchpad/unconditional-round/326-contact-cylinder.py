"""Same-rim, finite-Fourier exclusion of the three 323 false-contact columns."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
moment = import_module("326-contact-moment")
w, Iv, Cx, const = moment.w, moment.Iv, moment.Cx, moment.const
bound = moment.source.bounds
tilt, kappa = moment.TILT, moment.KAPPA
end = 24
last_correction = 18


def conj(z):
    return Cx(z.re, -z.im)


def mid(z):
    return (z.lo+z.hi)*0.5


def multiply(values, b):
    return [values[n] + (values[abs(n-1)]+values[n+1])*const(b/2) for n in range(len(values)-1)]


def data(row,a,frequency,ratio,clock=(3,5,8)):
    coeff = moment.flat_column(row)
    hrows = w.trace.bessel_rows(a, end+4)
    j = [bound(v) for v, _ in hrows]
    h = [Cx(v,bound(y)) for v, (_,y) in zip(j,hrows)]
    je = [bound(w.trace.j_interval(n,frequency*a)) for n in range(end+5)]
    f,g,d,gamma = [],[],[],[]
    for n in range(end+4):
        hn = h[n]*const(n/a)-h[n+1]
        jn = j[n]*const(n/a)-j[n+1]
        scatter = coeff[n] if n<len(coeff) else Cx(Iv(0))
        f.append(Cx(j[n]).timesi(n)+scatter*h[n])
        g.append(Cx(jn).timesi(n)+scatter*hn)
        gamma.append(hn/h[n])
        d.append(const(n/a)-const(frequency)*je[n+1]/je[n])
    if ratio != 1:
        cx, cy, divisor = clock
        def transform(z):
            return Cx((cx*z.re+cy*z.im)/divisor, const(ratio)*(-cy*z.re+cx*z.im)/divisor)
        f, g = [transform(z) for z in f], [transform(z) for z in g]
    return a,f,g,d,gamma


def apply_rate(z,rate,ratio,adjoint=False):
    if adjoint:
        return Cx(rate.re*z.re+rate.im*z.im*const(ratio),
                  rate.re*z.im-rate.im*z.re/const(ratio))
    return Cx(rate.re*z.re-rate.im*z.im/const(ratio),
              rate.re*z.im+rate.im*z.re*const(ratio))


def linear_term(f,g,d,gamma,b,ratio):
    hf = multiply(f,b)
    dhf = [z*weight for z,weight in zip(hf,d)]
    first = multiply(dhf,b)
    second = multiply(multiply(g,b),b)
    third = multiply(hf,b)
    return [2*u-v-apply_rate(t,rate,ratio,True) for u,v,t,rate in zip(first,second,third,gamma)]


def approximate_correction(f,g,d,gamma,b,start,ratio):
    # Witness selection only. The final interval test uses the rounded coordinates.
    def point(z):
        return complex(mid(z.re),mid(z.im))
    orders = np.arange(start-2,last_correction+3)
    off = np.diag(np.ones(len(orders)-1),1)
    H = np.kron(np.eye(len(orders))+float(b/2)*(off+off.T),np.eye(2))
    D = np.diag(np.repeat([mid(d[n]) for n in orders],2))
    r = float(ratio)
    G = np.zeros_like(D)
    for i, n in enumerate(orders):
        z = point(gamma[n])
        block = slice(2*i, 2*i+2)
        G[block, block] = [[z.real, -z.imag/r], [r*z.imag, z.real]]
    A = H@D@H-(H@H@G+G.T@H@H)/2
    linear = linear_term(f,g,d,gamma,b,ratio)
    rhs = np.array([[mid(linear[n].re),mid(linear[n].im)] for n in range(start,last_correction+1)])
    approx = -np.linalg.solve(A[4:-4,4:-4],rhs.ravel()).reshape(-1,2)/2
    def dyadic(x):
        return const(F(round(x*2**40),2**40))
    return [Cx(dyadic(x),dyadic(y)) for x,y in approx]


def verify(row,start,shared=False):
    a = F(231,100) if shared else F(row["a"])
    frequency = F(201,200) if shared else kappa
    ratio = F(1,2) if shared else F(1)
    a,f,g,d,gamma = data(row,a,frequency,ratio)
    b = a*tilt
    assert a*frequency < F(12,5) and tilt**2 <= (frequency**2-1)*(1-b)**2
    for n,v in enumerate(approximate_correction(f,g,d,gamma,b,start,ratio),start):
        f[n] = f[n]+v
        g[n] = g[n]+apply_rate(v,gamma[n],ratio)
    hf,hg = multiply(f,b),multiply(g,b)
    energy = Iv(0)
    for n in range(end+1):
        energy += (1 if n==0 else 2)*(d[n]*hf[n].abs2()-(conj(hf[n])*hg[n]).re)
    # All remote coefficients belong to the prescribed plane. This absolute
    # tail bound covers both signs of the work and the squared gradient tail.
    n0 = end+1
    L = (a/2)**(n0-3)/factorial(n0-3)
    series_ratio = (a/2)/(n0-2)
    assert n0>=11 and (1+b)**2 < F(3,2)
    assert (1+b)**2*(1+(2+1/ratio)*F(n0+1,2*(n0-2))) < 6
    assert a>=2 and (1+b)**2*(1+F(1,2)) < 3
    tail = 72*L**2/(1-series_ratio**2)
    assert tail < F(1,10**28)
    energy += Iv(-const(tail).hi,const(tail).hi)
    if start==(7 if shared else 6):
        assert energy.hi < (-F(1,100) if shared else -1)
        return

    assert start==(8 if shared else 7) and len(moment.flat_column(row))-1==16
    hrows = w.trace.bessel_rows(a,start)
    p = w.trace.abs2_bounds(hrows[start-1])[1]
    q = w.trace.abs2_bounds(hrows[start])[0]
    assert a*a*p < q and 2*start-1>=a*a
    sqrt_upper = F(1134,1000)
    assert sqrt_upper**2 > 1+F(2,start)
    c = 1-F(1,start)/ratio-(2*b+b*b)*(1+F(1,start)/ratio)*sqrt_upper
    assert c>(F(1,6) if shared else F(1,3))
    x = frequency*a
    assert x**2/(2*start*(1-x*x/(4*start))) < 1
    for n in range(start):
        assert F(float(max(abs(d[n].lo),abs(d[n].hi)))) < 16*(1+n)
        assert F(float(gamma[n].absup())) < 16*(1+n)*ratio
    assert (1+F(3,2)*b)**2 < 2
    ell = linear_term(f,g,d,gamma,b,ratio)
    low = sum(((1 if n==0 else 2)*ell[n].abs2()/(n+1) for n in range(start)),Iv(0))
    high = sum((2*ell[n].abs2()/n for n in range(start,end+1)),Iv(0))+const(tail)
    floor = F(21,1000) if shared else F(13,100)
    assert energy.lo > floor
    assert low.hi < 20**2 and F(float(high.hi)) < F(1,10**6)
    delta = F(1,4096) if shared else F(1,1024)
    remainder = floor-20*delta-64*delta**2-a*(F(1,1000)+140*delta)**2/(4*c)
    margin = F(1,100) if shared else F(7,100)
    assert remainder > margin
    factor = 297 if shared else 58
    assert all((1+n)*w.trace.abs2_bounds(hrows[n])[1] < factor**2 for n in range(start))
    print(f"Native {row['a']}, rim {a}: orders through {start-1}, radius {delta}, work < -{margin}.")


if __name__ == "__main__":
    w.wall.verify_constants()
    rows = json.loads(Path(__file__).with_name("323-native-columns.json").read_text())
    assert [F(r["a"]) for r in rows] == [F(921,400),F(2303,1000),F(461,200)]
    for row in rows:
        verify(row,6)
        verify(row,7)
        verify(row,7,True)
        verify(row,8,True)
