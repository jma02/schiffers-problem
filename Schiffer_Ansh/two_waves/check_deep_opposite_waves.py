"""Algebra used in the two prescribed waves result for deep poles."""
import sympy as s

x,C,L,M,v,E,J,I=s.symbols("x C L M v E J I")
# S = 1/x + C + L*x**2 + M*x**3 + ...
z = x/(1+C*x+L*x**3+M*x**4)
even = 2*v*z**2+E*z**3+J*z**4+I*z**5
actual = s.series(even,x,0,6).removeO()
expected = (2*v*x**2+(E-4*v*C)*x**3+(J-3*E*C+6*v*C**2)*x**4
            +(I-4*J*C+6*E*C**2-8*v*C**3-4*v*L)*x**5)
assert s.expand(actual-expected)==0
assert s.Matrix([[-3,6],[6,-8]]).det()==-12

U,V,W=s.symbols("U V W")
endpoint=s.series(U+V*z+W*z**2,x,0,3).removeO()
assert s.expand(endpoint-U-V*x-(W-C*V)*x**2)==0
# Arbitrary polynomials of a bounded endpoint, occurring from order 3 on.
for power in range(7):
    c=s.expand(endpoint**power)
    assert c.coeff(x,0).diff(C)==c.coeff(x,1).diff(C)==0
    assert c.coeff(x,2).diff(C,2)==0

rho,n=s.symbols("rho n",positive=True)
eta=rho/(4*n)
gain=4-((2-rho*eta/2)**2+2*n*eta**2)
assert s.simplify(gain-rho**2*(24*n-rho**2)/(64*n**2))==0
assert s.simplify((2-rho*eta/2)+rho*eta-2-rho**2/(8*n))==0
# sigma = exp(-lambda*d). q**d <= sigma**3.
sigma=s.symbols('sigma',positive=True)
K=1/sigma
assert s.simplify(1/K+K*sigma**3/sigma-2*sigma)==0
print("Fifth-order re-expansion, endpoint dependence, count and cutoff margins passed.")
