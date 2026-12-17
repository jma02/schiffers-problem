"""Check the finite and large terminal multipliers to third order."""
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


def logm(y):
    a1 = coefficient(y,3).subs(h,2*a*j)
    A,B,C = [a1.coeff(r,i) for i in range(1,4)]
    return s.expand(A*r+(B-A*A/2)*r**2+(C-A*B+A**3/3)*r**3)
u=s.symbols('u')

def even(expr):
    return s.expand((expr+expr.subs(a,-a))/2)
small = logm(y+u*r)
large = logm(1/r+x)
assert s.expand(even(small)+2*v*(y-b)*r**3) == 0
assert s.expand(even(large)+2*v*r**2+(2*v*(x-b)+6*w)*r**3) == 0

beta = s.symbols("beta")
p = -a*beta
for z, expected in [(y+u*r,-beta*v*(y-b)*r**2),
                    (1/r+x,-beta*v*r-(beta*(v*(x-b)+2*w)+2*beta*v/a)*r**2)]:
    m = coefficient(z,2)
    assert s.expand(m - m.coeff(r,1)**2*r**2/2-expected) == 0

for length in range(2,10):
    U = s.symbols("U:"+str(length))
    V = list(s.symbols("V:"+str(length)))
    V[-1] = V[0]
    W = s.symbols("W:"+str(length))
    area = sum(V[i]*U[i+1]-V[i+1]*U[i] for i in range(length-1))
    shift_num = 3*(W[0]-W[-1])-area
    actual = 0
    for i in range(length):
        down = large.subs(x,0) if i == 0 else small.subs(y,U[i-1])
        up = large if i == length-1 else small.subs(y,U[i+1])
        actual += even(up-down).subs({w:W[i],v:V[i]})
    assert s.expand(actual-2*r**3*(shift_num-V[0]*x)) == 0
    if length%2:
        d = s.symbols("d",nonzero=True)
        factors = [d if i%2 == 0 else 1/d for i in range(length)]
        changed = 3*(W[0]-W[-1])/d-sum(
            factors[i]*factors[i+1]/d*(V[i]*U[i+1]-V[i+1]*U[i])
            for i in range(length-1))
        assert s.simplify(changed-shift_num/d)==0
print("Sign parts, general coefficients, telescoping and rotation passed.")
