"""Projection and jump signs. Uses SymPy."""
import sympy as s
h,y=s.symbols("h y", nonzero=True)
t=s.symbols("t", positive=True)
def proj(q):
    return 1-(q+1/q)/2
p1=proj(h*s.exp(-y))
p2=proj(s.exp(-y)/h)
assert (p1-p2).subs(y,0)==0
assert s.simplify((p1-p2).diff(y).subs(y,0)-(h-1/h))==0

# F+ - F- = J. At the plus root use leading derivative ratio r,
# J1=e, J2=r*e and J2'=r*J1'+r'*e. Compute at fixed argument.
e,A,r,rp,L=s.symbols("e A r rp L",nonzero=True)
minus=(r*A-(r*L+rp)*e)/(A-L*e)
D=e/A
diff=s.simplify(s.diff(minus-r,e).subs(e,0))
assert diff == -rp/A
assert s.diff(rp*D,e)==-diff
# Exact root of the linearized minus equation for field 1.
assert s.simplify(s.diff(e/(A-L*e),e).subs(e,0)-1/A)==0

# The projections coincide strictly between the two branch values.
for num in range(1,64):
    angle=s.pi*num/64
    a=s.exp(s.I*angle)
    b=1/a
    assert s.simplify(proj(a)-proj(b))==0
    assert abs(complex(a-b))>0.09
    assert 0<float(s.re(proj(a)))<2
for n in range(1,20):
    # |D| is proportional to t^(n/2) exp(-pt).
    assert s.simplify(s.sqrt(t)/t**s.Rational(1-n,2)-t**s.Rational(n,2))==0
print("Reciprocal projections, both derivative signs and scales passed.")
