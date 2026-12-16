"""Independent algebra and local Helmholtz models for the winding formula."""
import math
import cmath
import sympy as S


def det(*cols):
    return S.Matrix.hstack(*cols).det(method="berkowitz").expand()


x, y, p, ps, pt = S.symbols("x y p ps pt", real=True)
f, u, v, H, G, K, L = [S.Matrix([1+j,2-j*j,(-1)**j,3*j*j*j-11*j])
                       for j in range(7)]
# At y=1/r times two, f_yy=-H-r v-p f, r_y=-r^2/2.
r = S.symbols("r", real=True)
W = -H-r*v-p*f
M = -K-r*G-ps*f-p*u
frames = [[f,u,v,H],[f,u,v,G]]
ds = [[u,H,G,K],[u,H,G,L]]
dt = [[v,G,W,L],[v,G,W,M]]


def deriv(i, jets):
    return sum(det(*(frames[i][:j]+[jets[i][j]]+frames[i][j+1:]))
               for j in range(4))


A,B = [det(*frame) for frame in frames]
assert A*B != 0
assert S.expand(deriv(0,ds)+deriv(1,dt)-2*det(f,u,G,H)+2*r*B) == 0
assert S.expand(deriv(0,dt)-deriv(1,ds)-2*det(f,G,v,H)+r*A) == 0

# Boundary solution with a simple Wronskian zero. Set f_y=(1,s,s^2,s^4)
# on the line. Helmholtz recursion gives the odd Taylor coefficients.
q = S.Matrix([1,x,x**2,x**4])
g = q-y**2*(q.diff(x,2)+q)/6+y**4*(q.diff(x,4)+2*q.diff(x,2)+q)/120
Wq = det(q,q.diff(x),q.diff(x,2),q.diff(x,3))
R = det(g,g.diff(x),g.diff(y),g.diff(x,y)).coeff(y,2)
U = det(g,g.diff(x),g.diff(y),g.diff(x,2)).coeff(y,3)
assert R == Wq/9 and U == Wq.diff(x)/45

# For each leading homogeneous polynomial, count its angular roots and
# independently unwrap the argument on an upper semicircle.
z = S.symbols("z",real=True)
for l in range(1,17):
    c = S.Integer(1)
    ell = z**l
    for j in range(0,l-1,2):
        c *= -S.Rational((l-j)*(l-j-1),(j+2)*(j+5))
        ell += c*z**(l-j-2)*(1-z**2)**(j//2+1)
    ell = S.expand(ell)
    assert S.expand((1-z*z)*ell.diff(z,2)-5*z*ell.diff(z)+l*(l+4)*ell) == 0
    assert S.Poly(ell,z).count_roots(-1,1) == l
    fn = S.lambdify(z,ell,"math")
    df = S.lambdify(z,ell.diff(z),"math")
    def val(t):
        return fn(math.cos(t))+1j*math.sin(t)*df(math.cos(t))/(l+4)
    vals = [val(math.pi*(1-j/1024)) for j in range(1025)]
    assert abs(sum(cmath.phase(w/v) for v,w in zip(vals,vals[1:]))/math.pi+l) < 1.e-9

# Actual wavenumber-one solutions with isolated negative indices.
D = S.cos(y)-S.cos(x)
E = 2*S.sin(x/S.sqrt(2))*S.sin(y/S.sqrt(2))
for first,index in [([S.cos(x),S.sin(x)],-1),([S.sin(x),S.sin(y)],-2)]:
    F = S.Matrix(first+[D,E])
    assert S.simplify(F.diff(x,2)+F.diff(y,2)+F) == S.zeros(4,1)
    fn = S.lambdify((x,y),det(F,F.diff(x),F.diff(y),F.diff(x,2)-S.I*F.diff(x,y)),"math")
    samples = [fn(0.05*math.cos(j*math.pi/64),0.05*math.sin(j*math.pi/64)) for j in range(129)]
    assert abs(sum(cmath.phase(w/v) for v,w in zip(samples,samples[1:]))/(2*math.pi)-index) < 1.e-8
print("Derivative identities, wall jets, orders 1 to 16 and both negative indices passed")
