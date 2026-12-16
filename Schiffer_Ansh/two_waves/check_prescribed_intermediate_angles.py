"""Prescribed angles in degrees at the crossing of orders 1 and 179.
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
N=6144
p=24
maxr=11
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
        lin=C[r+1][j]*fac[r][1]
        quad=C[r+2][j]*fac[r][2]
        cub=C[r+3][j]*fac[r][3]
        rad_re=rad_im=arb(0)
        for k in range(r+4,p+1):
            z=C[k][j]
            rad_re=rad_re+abs(z.real)*fac[r][k-r]
            rad_im=rad_im+abs(z.imag)*fac[r][k-r]
        verts=(mid-lin+quad-cub,mid-(lin+quad)/3+cub,
               mid+(lin-quad)/3-cub,mid+lin+quad+cub)
        re.append([bounds(v.real+arb(0,rad_re),r) for v in verts])
        im.append([bounds(v.imag+arb(0,rad_im),r) for v in verts])
    return re,im
D=[cell(j) for j in range(N//2+1)]
def flip(X):
    # G is even: reverse Bernstein vertices and negate odd derivatives.
    return [[(-b,-a) if r%2 else (a,b) for a,b in reversed(vals)] for r,vals in enumerate(X)]
data=D+[(flip(R),flip(I)) for R,I in D[-2:0:-1]]
print("Enclosures complete for",len(data),"cells",flush=True)

def intersect(I,J):
    return [(max(x,u),min(y,v)) for x,y in I for u,v in J if x<=v and u<=y]
def keep(A,B,C,sg,l,u,d):
    # combine (1-x)(A+phase B)+x sg C using the same cubic Bernstein weights
    ends=[]
    for a,b,c in zip(A,B,C):
        ts=(b[0]*l,b[0]*u,b[1]*l,b[1]*u)
        z=(d*sg*c[0],d*sg*c[1])
        ends.append((a[0]*d+min(ts),a[1]*d+max(ts),min(z),max(z)))
    out=[(0,scale)]
    for sign in (0,1):
        # exists a nonpositive possible vertex
        hi=-1
        lo=scale+1
        for a0,a1,c0,c1 in ends:
            a,c=(a0,c0) if sign==0 else (-a1,-c1)
            if a<=0 and c<=0: hi=scale;break
            if a<=0:hi=max(hi,(scale*(-a)+c-a-1)//(c-a))
            elif c<=0:lo=min(lo,scale*a//(a-c))
        if hi+1<lo:
            out=intersect(out,[(0,hi)]*(hi>=0)+[(lo,scale)]*(lo<=scale))
    return out
def count(lead,sg,l,u,d):
    events={}
    def upd(ran,k):
        for i,j in ran:
            events[i]=events.get(i,0)+k
            events[j+1]=events.get(j+1,0)-k
    prev=[]
    for j,(R,I) in enumerate(data):
        a,b=(R,I) if lead==0 else (I,R)
        c=data[j-rot][0]
        cur=[]
        now=[(0,scale)]
        for r in range(maxr):
            now=intersect(now,keep(a[r],b[r],c[r],sg,l,u,d))
            if not now: break
            if r==maxr-1: return 9999
            cur.append(now)
            upd(now,1)
            if r<len(prev):
                upd(intersect(now,prev[r]),-1)
        prev=cur
    high=val=0
    for t in sorted(events):
        val+=events[t]
        high=max(high,val)
    assert val==0
    return high

def solve(lead,sg,l,u,d):
    n=count(lead,sg,l,u,d)
    if n<358:
        return (1,n,d)
    assert d < (1<<20), (lead,sg,l,u,d,n)
    A=solve(lead,sg,2*l,l+u,2*d)
    B=solve(lead,sg,l+u,2*u,2*d)
    return (A[0]+B[0],max(A[1],B[1]),max(A[2],B[2]))

for degrees in (30,45,60,90,120,135,150):
    rot,remainder=divmod(N*degrees,360)
    assert remainder==0
    # Row 3 is the real component at the second incidence.
    result=[solve(lead,sg,-1,1,1) for lead in (0,1) for sg in (-1,1)]
    print(degrees, result,flush=True)
