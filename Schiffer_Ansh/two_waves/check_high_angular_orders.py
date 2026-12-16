"""Certify the order 330 and 351 annulus at k=1 and its third-circle test.
Requires python-flint. No numerical discretization of an obstacle is used.
"""

from flint import arb, acb, ctx
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 432

def H(m,r):
    t=r.mid()
    f=acb(t.bessel_j(m),t.bessel_y(m))
    g=m/t*f-acb(t.bessel_j(m+1),t.bessel_y(m+1))
    assert t>340 and m<=700 and r.rad()<arb("1e-40")
    err=2*(abs(f)+abs(g))*r.rad()
    y=arb(0,err)
    return f+acb(y,y)
def gap(m,u,v):
    return (H(m,u).conjugate()*H(m,v)).imag
def dH(m,r):
    return (m/r)*H(m,r)-H(m+1,r)
def jac(u,v):
    return [[(dH(m,u).conjugate()*H(m,v)).imag,
             (H(m,u).conjugate()*dH(m,v)).imag] for m in (330,351)]
def inv(M):
    (p,q),(r,s)=M
    D=p*s-q*r
    assert abs(D)>0
    return [[s/D,-q/D],[-r/D,p/D]]
def dot(p,v):
    return sum(x*y for x,y in zip(p,v))

x=arb("348.9265406826572686391243153436456824895671067276792933020")
y=arb("365.4032820119308013613699614459219148420079601186248909099")
rad=arb("1e-49")
a=x+arb("0 +/- 1e-49")
b=y+arb("0 +/- 1e-49")
B=inv(jac(x,y))
J=jac(a,b)
for i,p in enumerate(B):
    assert abs(dot(p,[gap(m,x,y) for m in (330,351)])) < rad/2
    assert sum(abs(int(i==j)-dot(p,col)) for j,col in enumerate(zip(*J))) < arb("0.1")
assert b<366
for m in range(366):
    if m not in (330,351):
        assert abs(gap(m,a,b))>0,m
c=b*b/a
assert 382<c<383
for m in (330,351):
    assert abs(gap(m,a,c))>0
    slope=(H(m,a).conjugate()*dH(m,b)).imag
    assert slope>0 if m==330 else slope<0
print("Only orders 330 and 351. Transition radius",c)

# The radial vectors are not simultaneously zero between b and c.
# On (b,367] neither phase has room to advance by pi.
assert b>365 and c<383
def sine(m,r):
    v=gap(m,a,r)
    w=(H(m,a).conjugate()*dH(m,r)).imag+v/(2*r)
    return abs(v)/(v*v+w*w).sqrt()
def cover(left,right):
    mid=(left+right)/2
    if any(sine(j,mid)>(right-left)/2 for j in (330,351)):
        return 1
    assert right-left>arb("1e-6")
    return cover(left,mid)+cover(mid,right)
print("Radial subintervals",cover(arb(367),arb(383)))

# Hankel recurrence at an exact midpoint followed by an ODE enclosure.
ctx.prec=1800
J=700
t=c.mid()
w=[acb(t.bessel_j(i),t.bessel_y(i)) for i in range(2)]
for i in range(1,J+1):
    w.append((2*i/t)*w[i]-w[i-1])
hs=[]
for i,f in enumerate(w[:J+1]):
    err=2*c.rad()*(abs(f)+abs(i/t*f-w[i+1]))
    y=arb(0,err)
    hs.append(f+acb(y,y))
assert hs[J].imag < 2*hs[J-1].imag < 0 and hs[J].imag < -arb("1e110")

# Taylor coefficient tables on equally spaced centers.
ctx.prec=256
co=[(acb(0,1)**((j-1)%4)/hs[j]).real for j in range(J)]
N=16384
step=arb.pi()/N
degree=26
vec=[acb(0)]*N
for j in range(J): vec[j]=vec[-j]=acb(co[j])
tables=[]
for q in range(degree+1):
    tables.append([z.real for z in acb.dft(vec)[:N//2+1]])
    for j in range(1,J):
        vec[j]*=acb(0,j)*step/(q+1)
        vec[-j]=vec[j].conjugate()
    vec[0]=acb(0)
rem=2*sum(abs(z) for z in vec[:J])
print("scaled remainder",rem)
err0=rem+arb("1e-99")
err1=(degree+1)*rem+arb("1e-99")
assert rem<arb("1e-38")
bad=[]
cand=[]
for i,row in enumerate(zip(*tables)):
    delta=err0+sum(map(abs,row[1:]))
    if abs(row[0])>delta: continue
    cand.append(i)
    if not abs(row[1])>err1+sum(j*abs(t) for j,t in enumerate(row) if j>=2): bad.append(i)
assert not bad and 2*len(cand)==632
print("At most",2*len(cand),"zeros on the full circle, counting multiplicities.")
sgn=[]
for t in tables[0]:
    assert abs(t)>arb("1e-99")
    sgn.append(1 if t>0 else -1)
count=2*sum(a!=b for a,b in zip(sgn,sgn[1:]))
assert count==632
print("Matching lower bound from sign changes:",count)
