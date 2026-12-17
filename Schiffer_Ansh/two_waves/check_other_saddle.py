"""Independent decaying solution, contour orientations and Hermite rotation."""
import mpmath as mp
import sympy as sp

x,y,z=sp.symbols("x y z",positive=True)
# x=1+X, y=1-Y, so U_XY=-U is U_xy=U.
U=sp.exp(-2*sp.sqrt(x*y))/sp.sqrt(x)
assert sp.simplify(U.diff(x,y)-U)==0
mp.mp.dps=32
def model(X,minusY):
    return mp.exp(-2*mp.sqrt((1+X)*(1+minusY)))/mp.sqrt(1+X)
def check(T,s):
    T,s=mp.mpf(T),mp.mpf(s)
    W0=model(0,0)
    P=s*mp.quad(lambda r: mp.exp(-s*r)*model(r,0),[0,1,mp.inf])-W0
    Q=mp.quad(lambda r: mp.exp(-r/s)*model(0,r),[0,1,mp.inf])/s-W0
    assert abs(P+Q+W0)<mp.mpf('1.e-27')
    def integrand(v):
        a=s*mp.exp(v)
        # P(log zeta) = sqrt(pi*zeta) exp(zeta+1/zeta)
        # * erfc(1/sqrt(zeta)) + a single-valued term.
        # Upper minus lower at -a uses erfc(b)+erfc(-b)=2.
        h=mp.j*mp.sqrt(a)
        jump=mp.sqrt(mp.pi)*h*mp.exp(-a-1/a)*(mp.erfc(1/h)+mp.erfc(-1/h))
        return mp.exp(-2*T*mp.cosh(v))*jump/(2*mp.pi*mp.j)
    left=mp.quad(integrand,[-6,-2,0])
    right=mp.quad(integrand,[0,2,6])
    assert left.real>0 and right.real>0
    assert abs((left+right)/model(T/s,T*s)-1)<mp.mpf('1.e-22')
for T,s in [(2,1),(3,mp.mpf('0.4')),(5,3),(8,mp.mpf('0.7'))]:
    check(T,s)
for n in range(20):
    rotated=sum(sp.factorial(n)*z**(n-2*j)/(2**j*sp.factorial(j)
                    *sp.factorial(n-2*j)) for j in range(n//2+1))
    assert sp.expand(rotated-sp.I**(-n)*sp.hermite_prob(n,sp.I*z))==0
print("PDE, cancellation, both cut contributions and 20 Hermite checks passed.")
