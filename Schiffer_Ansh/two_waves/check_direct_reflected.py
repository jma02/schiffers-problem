"""Verify the terminal multipliers and two sign differences exactly."""
import sympy as s

r,d,a,v,w,b,x,y,c,h,j = s.symbols("r d a v w b x y c h j")
p = -a**2
# r = 1/S and q = 1/(S-d)
q = r/(1-r*d)
Z = lambda t: v*t + w*t**2 + c*t**3
step = s.series(Z(r)-Z(q),r,0,5).removeO()
der = s.series(-q**2*(v+2*w*q+3*c*q**2),r,0,5).removeO()
# First neglected term in the normalized trace ratio has order 2.
ratio = 1+h*d*r**2
def integrate(poly):
    return s.expand(sum(k*s.factorial(m)/a**(m+1)
                        for (m,), k in s.Poly(poly,d).terms()))
def coefficient(other, order, differentiate=False):
    ker = sum((-p)**n*step**(n-1)*(other-b)**n/
              (s.factorial(n-1)*s.factorial(n)) for n in range(1,4))
    if differentiate:
        ker = s.diff(ker,x)
    poly = s.series(ker*der*ratio,r,0,order+1).removeO()
    return integrate(poly)

finite = coefficient(y,2)
assert s.expand(finite+a*v*(y-b)*r**2)==0
large = coefficient(1/r+x,2)
loglarge = s.expand(large-large.coeff(r,1)**2*r**2/2)
assert s.expand(loglarge-(-a*v*r+(-a*(v*(x-b)+2*w)-2*v)*r**2))==0
slope = coefficient(1/r+x,3,True)
logslope = s.expand(slope-slope.coeff(r,2)*large.coeff(r,1)*r**3)
assert s.expand(logslope-(-a*v*r**2+(-2*a*w-2*v)*r**3))==0
def jump(expr):
    return s.expand(expr/a-(expr/a).subs(a,-a))
assert jump(finite) == 0
assert s.expand(jump(loglarge.subs(v,j)-loglarge.subs(x,0))
                -4*(v-j)*r**2/a)==0
assert s.expand(jump(logslope)+4*v*r**3/a)==0
print("Finite and large multipliers, terminal derivative and sign jumps passed.")
