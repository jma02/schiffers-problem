"""Finite coefficient tests for separating the exponential on long lists."""
import sympy as s

x,y,z,t,C=s.symbols("x y z t C")
# Recursion in t=1/C with x=t*z. Entries are rational functions of z.
# Write y=t*z/(1+z)*(1-g*y) via (1+z)y=t*z-t*z*g*y.
def product(a,b,n):
    return [s.cancel(sum(a[j]*b[h-j] for j in range(h+1)))
            for h in range(n+1)]

def growth(v):
    num,den=s.cancel(v).as_numer_denom()
    assert den.subs(z,0)!=0
    assert not z in s.cancel(den/(1+z)**s.degree(den,z)).free_symbols
    return s.degree(num,z)-s.degree(den,z)

N=7
for sign in [1,-1]:
    b=[s.Integer(0)]
    # g=x+sign*2*y+x*y.
    for n in range(1,N+1):
        sq=product(b,b,n-1)
        correction=2*sign*sq[n-1]+(z*(b[n-2]+sq[n-2]) if n>=2 else 0)
        b.append(s.cancel(z/(1+z)*((n==1)*1-correction)))
        assert growth(b[n]) <= n-1
    p=b
    for j in range(1,4):
        for n in range(j,N+1):
            assert growth(p[n])<=n-j
        p=product(p,b,N)

# Pure x^n is the only contributor at z^n at infinity.
q=s.symbols("q")
for n in range(1,7):
    P=s.cancel(q*z**n+sum(z**(n-r)*b[r] for r in range(1,n+1)))
    assert s.limit(P/z**n,z,s.oo)==q

# Every series other than the common factor has a polynomial witness.
for D in [(x-y)**5+x**11, x**4*(x-y)**2+7*x**8, (x-y)**3-5*x**6, 3+y]:
    poly=s.Poly(D.subs(y,x+x**2*z),x)
    r=min(m[0] for m in poly.monoms())
    leading=poly.nth(r)
    assert leading!=0
    curve=x-C*x**2+(C**2-7)*x**3-13*x**4
    residual=s.Poly(D.subs(y,curve),x)
    assert s.expand(residual.nth(r)-leading.subs(z,-C))==0
print("Two-axis rescaling, order bounds, leading coefficient and graph witnesses passed.")
