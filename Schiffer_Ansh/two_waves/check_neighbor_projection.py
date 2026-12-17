"""The angular multiplier and the resolvent selection at -1."""
from fractions import Fraction as F
from math import comb,factorial,prod
for h in range(-31,32,2):
    v=F(h,2)
    for j in range(17):
        # Integration by parts in the limiting angular equation (6).
        integrated = F(-2) if not j else (-2*j)*sum(
            (-1)**l*comb(j-1,l)/(v+1+l) for l in range(j))
        original = -2*sum((-1)**l*comb(j,l)*v/(v+l) for l in range(j+1))
        multiplier = F(-2*factorial(j),prod(v+l for l in range(1,j+1)))
        assert integrated == original == multiplier

# One exceptional term, two other terms analytic at -1.
# Include a common nonperiodic mode which cancels in the total.
from sympy import Matrix, diag, eye, symbols, simplify
x=symbols("x")
P=Matrix([[1,4,0],[0,1,1],[1,0,1]])
def basis(*a):
    return P*Matrix(a)
def op(*a):
    return P*diag(*a)*P.inv()
Ms=[op(-1,2,1),op(3,2,1),op(4,2,1)]
fs=[basis(5,3,1),basis(0,-2,2),basis(0,-1,4)]
even,odd=basis(0,0,7),basis(5,0,0)
for n in range(12):
    assert sum((M**n*f for M,f in zip(Ms,fs)),basis(0,0,0))==even+(-1)**n*odd
for j,(M,f) in enumerate(zip(Ms,fs)):
    v=(x*eye(3)-M).inv()*f
    assert ((x+1)*v).applyfunc(lambda u:simplify(u).subs(x,-1)) == (
        odd if not j else basis(0,0,0))
assert Ms[0]*odd == -odd
print("Sampled half frequencies, limiting integral and one exceptional residue passed.")
