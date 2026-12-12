"""Interval certificates for the endpoint argument. Requires python-flint.

Coefficients are real balls or polynomials in z over real balls. A Series
uses integer powers of exp(zeta/2) up to 8 (weighted degree four).
"""

from flint import arb, arb_poly as P, arb_mat, ctx
from check_center_value import a, b, x, y, gap, jacobian, inverse, apply_row, H, dH

# Re-enclose the crossing in a much smaller box for the resultant.
ctx.prec=1024
c,d=x.mid(),y.mid()
for _ in range(5):
    inv=inverse(jacobian(c,d))
    F=[gap(m,c,d) for m in (1,20)]
    c=(c-apply_row(inv[0],F)).mid()
    d=(d-apply_row(inv[1],F)).mid()
wide_a,wide_b=a,b
a=c+arb("0 +/- 1e-180")
b=d+arb("0 +/- 1e-180")
assert wide_a.contains(a) and wide_b.contains(b)
# Bound center residual and the derivative of Newton's fixed-matrix map.
J=jacobian(a,b)
for i,row in enumerate(inverse(jacobian(c,d))):
    assert abs(apply_row(row,[gap(m,c,d) for m in (1,20)]))<arb("1e-181")
    assert sum(abs(int(i==j)-apply_row(row,col)) for j,col in enumerate(zip(*J)))<arb("0.1")


def slope(m,r):
    return -(H(m,a).conjugate()*dH(m,r)).imag/abs(H(m,a))

z=P([0,1])
rows=(1,-1,20,-20)
A=[b*slope(abs(j),b) for j in rows]
C=[a*slope(abs(j),a)*(a/b)**j for j in rows]
mat=arb_mat([[-d+c,c,j*(d-c),j*c] for j,d,c in zip(rows,A,C)])
iv=mat.inv()
K=8


class Series:
    def __init__(self,d=None):
        self.c={} if d is None else {i:(x if isinstance(x,P) else P([x])) for i,x in d.items() if i<=K}
    def __getitem__(self,i):
        return self.c.get(i,P())
    def __add__(self,other):
        if not isinstance(other,Series): other=Series({0:other})
        return Series({i:self[i]+other[i] for i in self.c.keys()|other.c.keys()})
    __radd__=__add__
    def __neg__(self): return self*(-1)
    def __sub__(self,other): return self+(-other)
    def __mul__(self,other):
        if not isinstance(other,Series): return Series({i:v*other for i,v in self.c.items()})
        c={}
        for i,v in self.c.items():
            for j,w in other.c.items():
                if i+j<=K: c[i+j]=c.get(i+j,P())+v*w
        return Series(c)
    __rmul__=__mul__
    def inte(self,other):
        # Integral of self against d(other) from the left end.
        c={}
        for i,v in self.c.items():
            for j,w in other.c.items():
                if j and i+j<=K: c[i+j]=c.get(i+j,P())+v*w*(arb(j)/(i+j))
        return Series(c)
    def exp(self):
        e=Series({0:1})
        for i in range(K//2,0,-1):
            e=(self*e)*(arb(1)/i)+1
        return e


def output(h,v):
    g=h+v
    t=(h*2).exp()-1
    beta=(v*2).exp()*(-a*a/4)+b*b/4
    res=[]
    for j,d,c in zip(rows,A,C):
        def radial(y,r):
            return y+y*y*y*((j*j-r*r)/6)+y*y*y*y*(-r*r/6)
        x=radial(g,a)*((v-h)*j).exp()*c
        # Solve X + beta*I_t X + beta^2/2*I_t^2 X + ... = x
        def correction(y):
            r=Series()
            power=Series({0:1})
            for i in range(1,K//2):
                power=power*beta*(arb(1)/i)
                y=y.inte(t)
                r=r+power*y
            return r
        X=x
        for i in range(K//2-1): X=x-correction(X)
        res.append(X-radial(h,b)*(h*(-j)).exp()*d)
    return [sum(row*iv[k,i] for i,row in enumerate(res)) for k in range(4)]


def graphs(p,q):
    # Revert the first two coordinates by substitution.
    h,v=p,q
    for i in range(K//2-1):
        p0,q0,_,_=output(h,v)
        h=h+(p-p0)
        v=v+(q-q0)
    _,_,r,s=output(h,v)
    return r,s


R,S=graphs(Series({2:1}),Series({2:z}))
A2=R[6]*arb("-0.5")
B2=S[6]*arb("-0.5")


def residual(k):
    # p2=A2, q2=B2/z. At order 8 the quadratic contribution is
    # p2^2 or q2^2. The cubic contribution is linear in p2 and q2.
    U=R if k==0 else S
    v1=graphs(Series({2:1,4:1}),Series({2:z}))[k][8]-U[8]-(1-k)
    v2=graphs(Series({2:1}),Series({2:z,4:1}))[k][8]-U[8]-k
    return (U[8]+v1*A2)*(z*z)+v2*B2*z+((B2*B2) if k else (A2*A2*z*z))


def sylvester(u,v,m,n):
    # Coefficients are in ascending order.
    mat=arb_mat([[u[i-k] if i>=k else 0 for i in range(m+n)] for k in range(n)]
                + [[v[i-k] if i>=k else 0 for i in range(m+n)] for k in range(m)])
    return mat.det()


u,v=residual(0),residual(1)
# Degree bounds 8 and 7 follow by counting occurrences of z in the
# homogeneous cubic and quartic terms, without testing rounded zeros.
assert all(c.contains(0) for c in list(u)[9:]+list(v)[8:])
assert abs(u[8])>2 and abs(v[7])>207
det=sylvester(u,v,8,7)
assert arb("1.12e29") < det < arb("1.13e29")
print("Sylvester determinant",det.str(12))

alpha,delta=R[6][0],R[6][3]
assert -21 < alpha < -20 and -4 < delta < -3
test=R[8][0]-arb("1.25")*alpha**2
assert 132 < test < 133
print("First coordinate alone",test.str(12))
print("Pure cubic coefficients",alpha.str(10),delta.str(10))

# A leading q = exp(zeta) and p = z exp(3 zeta/2).
_,branch=graphs(Series({3:z}),Series({2:1}))
mix=branch[7][1]
assert 111 < mix < 112
print("Mixed coefficient at 7/2",mix.str(12))
