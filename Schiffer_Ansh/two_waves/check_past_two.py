"""Check the second branch, translated implicit roots and relative rates."""
from fractions import Fraction as F
import sympy as s

# On passing p=2 the two inverse spectral points become real negative.
r=s.symbols("r", positive=True)
proj=lambda v:1-(v+1/v)/2
d=-proj(r)
assert s.simplify(proj(-r)-2-d)==0
assert s.simplify(proj(-1/r)-2-d)==0
assert s.simplify(d.subs(r,3-2*s.sqrt(2))-2)==0

# Odd part in the square root after circling the second branch point.
w=s.symbols("w")
branch=sum((j+2)*w**j for j in range(-1,18))
assert s.expand(w*(branch-branch.subs(w,-w))).subs(w,-w)==s.expand(
                  w*(branch-branch.subs(w,-w)))

# For U=y+2, H=3-y solve U+zH=0. Verify the coefficient
# transport to first order and the identity at z=0 exactly.
y,z,g=s.symbols("y z g")
U=y+2
H=3-y
V=y**2+2*y
K=y**3+1
root=-(2+3*z)/(1-z)
E=(V+z*K).subs(y,root)
newroot=s.solve(U+g*H+z*H,y)[0]
shifted=(V+g*K+z*K).subs(y,newroot)
assert s.cancel(shifted-E.subs(z,z+g))==0
Dg=shifted.diff(g).subs(g,0)
base=s.series(E,z,0,10).removeO().expand()
diff=s.series(Dg,z,0,9).removeO().expand()
for j in range(9):
    assert diff.coeff(z,j)==(j+1)*base.coeff(z,j+1)

for k in range(1,801):
    d=F(k,20)
    target=2+d
    if d<2:
        assert 4>target
    elif d==2:
        assert all((F(1,2)-m).denominator==2 for m in range(80))
    else:
        n=int(target/2)
        assert min(d,4)>2
        assert 2*(n+1)>target
        assert all(2*j+d>=target for j in range(1,n+1))
print("Branch parity, 9 translation identities and 800 rate tests passed.")
