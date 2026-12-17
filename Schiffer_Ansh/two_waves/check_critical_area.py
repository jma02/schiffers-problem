"""Fourth-order characteristic transfer and area identity."""
import sympy as s
A,v,w,d,x,h,Y,Z,b,C=s.symbols('A v w d x h Y Z b C')
p = -A**2
# x=1/T, h=backward displacement, A is a signed exponent.
def log_ratio(large):
    f = (0 if large else v)*x + w*x**2 + d*x**3
    old = sum(s.expand(f).coeff(x,i)*x**i*sum(
        s.binomial(i+n-1,n)*(x*h)**n for n in range(6-i))
              for i in range(1,4))
    delta = f-old
    deriv = -s.diff(old,h)
    y = (1/x if large else Y+Z*x)-b
    # J_s = -p y + p^2 y^2 delta/2+..., later powers start at x^6.
    expr = s.expand((-p*y+p**2*y**2*delta/2)*deriv)
    raw = sum(expr.coeff(x,i)*x**i for i in (2,3,4))
    raw = sum(s.expand(raw).coeff(h,j)*s.factorial(j)/A**(j+1)
              for j in range(6))
    raw = s.expand(raw)
    return s.expand(raw-raw.coeff(x,2)**2*x**4/2)

def even(t):
    return s.expand((t+t.subs(A,-A))/2)

first = log_ratio(True)
finite = log_ratio(False)
assert s.expand(first.coeff(x,2)+2*A*w)==0
assert s.expand(even(first)+6*w*x**3+(12*d-6*b*w)*x**4)==0
assert s.expand(finite.coeff(x,2)+A*v*(Y-b))==0
assert s.expand(even(finite)+2*v*(Y-b)*x**3+
                (6*w*(Y-b)+2*v*Z)*x**4)==0

# With equal quadratic coefficients the shift enters the even part at 4.
B,I,J=s.symbols("B I J")
r = s.series(2*B*x**3+I*x**4-(2*B*x**3/(1+C*x)**3+
              J*x**4/(1+C*x)**4),x,0,5).removeO().expand()
assert s.expand(r-(I-J+6*B*C)*x**4)==0
u = s.symbols("u")
g = u+w*x**2+d*x**3
bracket = s.expand(s.diff(g,x)/x+g/x**2)
assert bracket.coeff(x,0)==3*w and bracket.coeff(x,-1)==0

# Telescoping order two and order four with arbitrary endpoint data.
for n in range(1,19):
    vals = [0]+[j*j+4*j-2 for j in range(1,n+2)]
    vel = [0,0]+[3-j*j for j in range(2,n+2)]
    assert -sum(vel[j]*(vals[j+1]-vals[j-1]) for j in range(1,n+1))==(
        sum(vals[j]*vel[j+1]-vel[j]*vals[j+1] for j in range(1,n))
        -vel[n]*vals[n+1])
    assert sum(vel[j]*(vel[j+1]-vel[j-1]) for j in range(1,n+1))==vel[n]*vel[n+1]

# On a circle gamma(t)=z + R e^{it} + a R^{-1}e^{-it},
# integrate the antisymmetric form by Laurent coefficients.
z,R,a,t=s.symbols("z R a t",real=True)
f=z+R*t+a/(R*t)
fc=z+R/t+a*t/R
res=s.expand(f*s.diff(fc,t)-fc*s.diff(f,t)).coeff(t,-1)
assert s.simplify(res+2*(R**2-a**2/R**2))==0
print("Fourth-order even terms, shift sign, telescoping, Laurent area integral passed.")
