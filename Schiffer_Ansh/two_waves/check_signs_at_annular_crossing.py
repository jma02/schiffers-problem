"""Certificate for the annulus of angular orders 170 and 179.
Run with Python and python-flint. Only ball arithmetic and exact integers
enter comparisons. Use ordinary Python with assertions enabled.
"""
from flint import arb, acb, ctx
from math import factorial
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec=720
a=arb("169.781302819261798278200259718230212441130147232301797626297031724181293561001817")
b=arb("189.666243660205718870040752171148570702117459237577874216328293992322533746525034")
ra,rb=arb("1e-47"),arb("1e-48")
M=520

def jets(x,n):
    j=x.bessel_j(n)
    y=x.bessel_y(n)
    return j,y,n*j/x-x.bessel_j(n+1),n*y/x-x.bessel_y(n+1)

def tube(u,r):
    # State (J,Y,J',Y') satisfies an ODE of row norm < 12.
    # The norm of its change is bounded by 24*r times its initial norm.
    radius=24*r*sum(abs(t) for t in u)
    return tuple(t+arb(0,radius) for t in u)

def det(A,B):
    j,y,jp,yp=A
    m,r,mp,rp=B
    return j*r-y*m,jp*r-yp*m,j*rp-y*mp

assert a-ra>169 and b+rb<190 and 2+M*M/arb(169)**2<12
H=[]
for n in range(M+1):
    B=jets(b,n)
    y=tube(B,rb)
    H.append(acb(y[0],y[1]))
    if n>=190:
        continue
    A=jets(a,n)
    D,Da,Db=det(tube(A,ra),y)
    D0=det(A,B)[0]
    if n==170:
        assert (-Da)*ra>abs(D0)+abs(Db)*rb
    elif n==179:
        assert (-Db)*rb>abs(D0)+abs(Da)*ra
    else:
        assert not D.contains(0), n
print("Miranda signs and exclusion of all other angular orders passed")
assert H[M].imag < 0 and H[M].imag < H[M-1].imag < 0
assert 2*M/(b+rb)>3
# Positive frequencies including zero, without the common factor 2/(pi b).
g=[((acb(0,1)**((n-1)%4))/H[n]).real for n in range(M+1)]
print("tail starts after",M,"with |Y_M| >",abs(H[M].imag).abs_lower().str(4))
ctx.prec=160
assert all(abs(z-w)<arb("1e-32") for z,w in
           zip(acb.dft([acb(0),acb(1),acb(0),acb(0)]),
               [acb(1),acb(0,-1),acb(-1),acb(0,1)]))
N=4096
order=20
dx=arb.pi()/N
# Taylor coefficients for G(angle_j+dx*t). FLINT uses the negative DFT.
# The underlying real Fourier series is even, so also uses this sign.
coefs=[]
row=[acb(0) for _ in range(N)]
for n in range(-M,M+1):
    row[n%N]=acb(g[abs(n)])
for r in range(order+1):
    coefs.append([z.real for z in acb.dft(row)[:N//2+1]])
    for n in range(-M,M+1):
        row[n%N]*=acb(0,-n*dx/(r+1))
norm=2*sum(abs(z) for z in g)
error0=norm*(M*dx)**(order+1)/factorial(order+1)+2/abs(H[M].imag)
error1=norm*(M*dx)**(order+1)/factorial(order)+2*dx*(M+2)/abs(H[M].imag)
assert error0 < arb("1e-19") and error1 < arb("1e-17")

def values(j,t):
    p=coefs[-1][j]
    d=arb(0)
    for r in range(order-1,-1,-1):
        d=d*t+p
        p=p*t+coefs[r][j]
    return p+arb(0,error0),d+arb(0,error1)

def sign(u):
    return 1 if u>0 else -1 if u<0 else 0

def count(j,x,y,depth=0):
    assert depth<24
    p,d=values(j,arb((x+y)/2,(y-x)/2))
    if sign(p):
        return 0
    if sign(d):
        l=sign(values(j,x)[0])
        u=sign(values(j,y)[0])
        assert l*u!=0
        return int(l!=u)
    t=(x+y)/2
    return count(j,x,t,depth+1)+count(j,t,y,depth+1)

half=sum(count(j,arb(0 if j==0 else -1),arb(0 if j==N//2 else 1))
         for j in range(N//2+1))
print("Simple angular zeros on the open semicircle:",half)
print("Full disk count:",2*half,"  minimum for inner derivative:",2*170)
assert half==158<170
