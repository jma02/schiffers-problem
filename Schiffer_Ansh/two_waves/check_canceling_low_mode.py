"""Certificate for the annulus of angular orders 1 and 179.
Run with Python and python-flint. Only ball arithmetic and exact integers
enter comparisons. Use ordinary Python with assertions enabled.
"""
from flint import arb, acb, ctx
from math import factorial
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec=720
a=arb("164.509256044373714592155616076796154245827143856933142878165963514190548517318143")
b=arb("189.642299360348155682605454949376823981378017875008980009855720172206732121026856")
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

assert a-ra>164 and b+rb<190 and 1+1/arb(164)+M*M/arb(164)**2<12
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
    if n==1:
        assert (-Da)*ra>abs(D0)+abs(Db)*rb
    elif n==179:
        assert (-Db)*rb>abs(D0)+abs(Da)*ra
    else:
        assert not D.contains(0), n
print("Face signs and exclusion of all other angular orders passed")
assert H[M].imag < 0 and H[M].imag < H[M-1].imag < 0
assert 2*M/(b+rb)>3

# G real and imaginary parts at incidence 0. Positive common factor omitted.
g=[acb(0,1)**((n-1)%4)/H[n] for n in range(M+1)]
ctx.prec=180
assert all(abs(z-w)<arb("1e-32") for z,w in
           zip(acb.dft([acb(0),acb(1),acb(0),acb(0)]),
               [acb(1),acb(0,-1),acb(-1),acb(0,1)]))
N=16384
p=20
maxr=10
dx=arb.pi()/N
scale=1<<108
# For derivative r in t (theta=2*pi*j/N+dx*t), contribution of frequencies
# n>M, both signs, bounded geometrically as (M+j)^r <= M^r*(1+1/M)^(r*j).
assert arb(1+arb(1)/M)**maxr<arb(5)/4
tail=[4*(M*dx)**r/abs(H[M].imag) for r in range(maxr+1)]
total=2*sum(abs(z) for z in g)
error=[tail[r]+total*(M*dx)**(p+1)/factorial(p+1-r) for r in range(maxr+1)]

row=[acb(0) for _ in range(N)]
for n in range(-M,M+1):
    row[n%N]=g[abs(n)]
C=[]
for r in range(p+1):
    C.append(acb.dft(row)[:N//2+1])
    for n in range(-M,M+1):
        row[n%N]*=acb(0,-n*dx/(r+1))
def bounds(a,r):
    a=(a+arb(0,error[r]))*scale
    return int(a.lower().floor().unique_fmpz()),int(a.upper().ceil().unique_fmpz())
fac=[[factorial(k)//factorial(k-r) for k in range(r,p+1)]
     for r in range(maxr+1)]
def cell(j):
    re,im=[],[]
    for r in range(maxr+1):
        mid=C[r][j]*fac[r][0]
        rad_re=rad_im=arb(0)
        for k in range(r+1,p+1):
            z=C[k][j]
            rad_re=rad_re+abs(z.real)*fac[r][k-r]
            rad_im=rad_im+abs(z.imag)*fac[r][k-r]
        re.append(bounds(mid.real+arb(0,rad_re),r))
        im.append(bounds(mid.imag+arb(0,rad_im),r))
    return re,im
data=[cell(j) for j in range(N//2+1)]
print("Enclosures complete for",len(data),"cells",flush=True)

def negate(a):
    return (-a[1],-a[0])
def hit(i,j,f,h):
    # Restrict [i,j] to where (1-u)f + u h may have a zero.
    for a,b in ((f[0],h[0]),(-f[1],-h[1])):
        if a>0:
            if b>0: return 1,0
            i=max(i, scale*a//(a-b))
        elif b>0:
            j=min(j, (scale*(-a)+b-a-1)//(b-a))
    return i,j

def count(lead,sg,l,u,d):
    # Normalize to (1-x)*(A+tB) + x*sg*C, 0<=x<=1, l/d<=t<=u/d
    changes={}
    def update(i,j,k):
        changes[i]=changes.get(i,0)+k
        changes[j+1]=changes.get(j+1,0)-k
    prev=[(1,0)]*(maxr+1)
    for j,(R,I) in enumerate(data):
        a,b=(R,I) if lead==0 else (I,R)
        c=data[N//2-j][0]
        i0,i1=0,scale
        cur=[]
        for r in range(maxr+1):
            A=a[r]
            B=b[r]
            ct=c[r] if sg*(-1)**r>0 else negate(c[r])
            prod=(l*B[0],l*B[1],u*B[0],u*B[1])
            f=(d*A[0]+min(prod),d*A[1]+max(prod))
            i0,i1=hit(i0,i1,f,(d*ct[0],d*ct[1]))
            if i0>i1: break
            if r==maxr: return 9999
            cur.append((i0,i1))
            update(i0,i1,1)
            if r<len(prev):
                t0=max(i0,prev[r][0])
                t1=min(i1,prev[r][1])
                if t0<=t1: update(t0,t1,-1)
        prev=cur
    high=val=0
    for t in sorted(changes):
        val+=changes[t]
        high=max(high,val)
    assert val==0
    return high

def solve(lead,sg,l,u,d):
    n=count(lead,sg,l,u,d)
    if n<179:
        return (1,n,d)
    assert d<1024,(lead,sg,l,u,d,n)
    A=solve(lead,sg,2*l,l+u,2*d)
    B=solve(lead,sg,l+u,2*u,2*d)
    return (A[0]+B[0],max(A[1],B[1]),max(A[2],B[2]))
for lead in (0,1):
    for sg in (-1,1):
        result=solve(lead,sg,-1,1,1)
        print(lead,sg,result,flush=True)
        assert result[1]<=171
