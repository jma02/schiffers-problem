"""Outward-rounded physical sign boxes for one connected large disk sign domain."""

from collections import deque
from decimal import Decimal
from pathlib import Path
import subprocess
import sys

import numpy as np
from flint import acb, arb, ctx

if len(sys.argv) == 1:
    first = Decimal("7.0155")
    end = Decimal("7.05")
    bounds = []
    while first < end:
        last = min(first + Decimal(".002"), end)
        result = subprocess.run([sys.executable, "-B", str(Path(__file__)),
                                 str(first), str(last)], capture_output=True,
                                text=True, check=True)
        rows = result.stdout.splitlines()
        bounds.append(tuple(map(Decimal, rows[-1].split())))
        print(first, last, rows[-1], flush=True)
        first = last
    mins = [min(row[j] for row in bounds) for j in range(3)]
    print("Uniform lower bounds (area, pressure, excess):", *mins)
    sys.exit(0)

ctx.prec = 150
cut = 60
scale = 10**7
k = arb(sys.argv[1]) if len(sys.argv)>1 else arb("7.02")
if len(sys.argv)>2:
    k = k.union(arb(sys.argv[2]))
phase = acb(0, 7*arb.pi()/16).exp()
r_first, r_last, radial_divisor = 180, 398, 400
angle_first, angle_last, angle_divisor = 484, 720, 720


def integer_interval(x):
    return (int((scale*x).lower().floor().unique_fmpz()),
            int((scale*x).upper().ceil().unique_fmpz()))


def split_integer(x):
    lo, hi = integer_interval(x)
    mid = (lo+hi)//2
    return mid, max(mid-lo, hi-mid)


def bessel_values(z):
    center=z.mid()
    dz=z.rad()
    j0=[center.bessel_j(n) for n in range(cut+2)]
    y0=[center.bessel_y(n) for n in range(cut+2)]
    def enclose(vals):
        out=[]
        for n in range(cut+1):
            wp=n/center*vals[n]-vals[n+1]
            M=2+(n+1)/z.lower()
            S=max(abs(vals[n]).upper(), (abs(wp)/M).upper())*(M*dz).exp()
            change=dz*abs(wp)+dz*dz*M*M*S/2
            out.append(arb(vals[n].mid(),vals[n].rad()+change))
        return out
    return enclose(j0),enclose(y0)


k_j,k_y=bessel_values(k)
h=[acb(a,b) for a,b in zip(k_j,k_y)]
co = [(phase*(1 if n==0 else 2)*acb(0,1)**(n+1)/h[n]).real for n in range(cut)]
hc=[acb(k.mid().bessel_j(n),k.mid().bessel_y(n)) for n in range(cut)]
cc=[(phase*(1 if n==0 else 2)*acb(0,1)**(n+1)/hc[n]).real for n in range(cut)]
dc=[(-phase*(1 if n==0 else 2)*acb(0,1)**(n+1)*
     (n/k*h[n]-h[n+1])/(h[n]*h[n])).real for n in range(cut)]
r_min = arb(r_first)/radial_divisor
growth = 2*cut/k - 1
assert h[cut].imag < h[cut-1].imag < 0
assert growth*r_min > 1
tail = 4/arb.pi() * r_min**(-cut) / abs(h[cut].imag) / (1-1/(growth*r_min))
assert tail < arb("1e-24")


def row(r_left,r_right, derivative=False):
    # x=-log r. F''=(n^2-k^2*exp(-2x))F. The scaled state (F,F'/M)
    # grows in max norm by at most exp(M*distance), M=n+k.
    x_lo, x_hi = -r_right.log(), -r_left.log()
    x0 = (x_lo+x_hi)/2
    dx = (x_hi-x_lo)/2
    z = k*(-x0).exp()
    js,ys=bessel_values(z)
    values=[]
    for n in range(cut):
        f = js[n]*h[n].imag - ys[n]*h[n].real
        fp = -n*f + z*(js[n+1]*h[n].imag - ys[n+1]*h[n].real)
        M = n+k
        sup = max(abs(f).upper(),(abs(fp)/M).upper())*(M*dx).exp()
        if derivative:
            change = M*M*dx*sup
            enclosed = arb(fp.mid(), fp.rad()+change)
        else:
            change = dx*abs(fp) + M*M*dx*dx*sup/2
            enclosed = arb(f.mid(), f.rad()+change)
        values.append(split_integer(co[n]*enclosed))
    return np.array(values,dtype=np.int64).T


def angles():
    vals=[]
    for j in range(angle_first,angle_last):
        a=(arb(j)*arb.pi()/angle_divisor).union(arb(j+1)*arb.pi()/angle_divisor)
        vals.append([split_integer((n*a).cos()) for n in range(cut)])
    return np.array(vals,dtype=np.int64).transpose(2,0,1)


def sign_bounds(centers,radii,cosines,cos_err):
    total = int((np.abs(centers)+radii).sum())*(scale+3)
    assert 4*total < 2**63
    main = cosines@centers
    err = np.abs(cosines)@radii + cos_err@(np.abs(centers)+radii)
    return main-err, main+err


cm,cr = angles()
table=[]
for i in range(r_first,r_last):
    a,b=row(arb(i)/radial_divisor,arb(i+1)/radial_divisor)
    lo,hi=sign_bounds(a,b,cm,cr)
    table.append(hi<-(scale**2//10000+2))
table=np.array(table)

# Reach the selected negative component from the soft wall along angle pi.
# At x=0 the field is zero. Its x-derivative stays strictly negative on
# the entire segment down to the center of the last certified radial box.
deriv=row(arb(r_last-1)/radial_divisor,arb(1),derivative=True)
edge=np.array([(-1)**n*scale for n in range(cut)],dtype=np.int64)[None,:]
_,connection=sign_bounds(*deriv,edge,np.zeros_like(edge))
assert connection[0]<-scale**2
assert tail < arb("1e-20")
assert table[-1,-1]

seed=(len(table)-1,table.shape[1]-1)
queue=deque([seed])
table[seed]=False
weighted=0
count=0
while queue:
    j,i=queue.popleft()
    weighted+=2*(j+r_first)+1
    count+=1
    for jj,ii in ((j+1,i),(j-1,i),(j,i+1),(j,i-1)):
        if 0<=jj<table.shape[0] and 0<=ii<table.shape[1] and table[jj,ii]:
            table[jj,ii]=False
            queue.append((jj,ii))
area=arb(weighted)*arb.pi()/(radial_divisor**2*angle_divisor)
print("Boxes on half disk",count, "full area lower",area)

# Fix the eight largest-magnitude samples in the sign runs of the physical
# radial conormal on 0 <= theta <= pi, and prove their alternate signs.
signs=[]
floors=[]
marks=[]
for j in range(361):
    theta=arb(j)*arb.pi()/360
    cs=[(n*theta).cos() for n in range(cut)]
    q0=sum(cc[n]*cs[n] for n in range(cut))
    d=sum(dc[n]*cs[n] for n in range(cut))
    q=(q0+(k-k.mid())*d)*(-2/arb.pi())
    sign=1 if q>tail else -1 if q<-tail else 0
    if not sign:
        continue
    lower=(abs(q)-tail).lower()
    if not signs or sign!=signs[-1]:
        signs.append(sign);floors.append(lower);marks.append(j)
    elif lower>floors[-1]:
        floors[-1]=lower;marks[-1]=j
assert len(signs)>=8
assert min(floors)>arb(".001")
print("Half-circle samples",marks, "conormal margin",min(floors))
assert arb("2.4048").bessel_j(0)>0
assert arb("2.4048")**2<8 # J1(x) >= (x/2)(1-x^2/8) before 2.4048
excess=area+7*arb.pi()*(arb("2.4048")/k)**2-arb.pi()
print("Faber-Krahn excess",excess)
assert excess>0
print(*(str(int((v*10**8).lower().floor().unique_fmpz())/10**8)
        for v in (area,min(floors),excess)))
