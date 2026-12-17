"""Local transform and transition checks. Uses sympy and mpmath."""
import sympy as s
import mpmath as mp
q,b=s.symbols("q b")
for e in (-1,1):
    # Numerator after subtracting the direct reflected pole, A=1.
    R=(e*s.exp(e*b)-q*s.exp(b/q))/(q-e)
    assert s.simplify(s.limit(R,q,e)-(e*b-1)*s.exp(e*b))==0
    for j in range(10):
        assert s.simplify((e*e**j-q*(1/q)**j).subs(q,e))==0

# An explicit solution sums sign(i-j) x^i v^j/(i!j!).
# The derivative with z=x+v fixed, w=x-v, at w=0 is I0(z)+I1(z).
for i in range(14):
    for j in range(14):
        assert (s.sign(i+1-j)-s.sign(i-j-1))/2 == (
            int(i==j)+s.Rational(1,2)*int(abs(i-j)==1))
mp.mp.dps=42
def norm(z):
    return mp.sqrt(2*mp.pi*z)*mp.exp(-z)*(mp.besseli(0,z)+mp.besseli(1,z))
for radius in [100,200,800,2700]:
    for j in range(11):
        z=radius*mp.exp(mp.j*mp.pi*j/20)
        assert abs(norm(z)-2)<2/radius
    # On the opposite ray the leading coefficient vanishes.
    z=mp.mpf(radius)
    assert abs(mp.sqrt(2*mp.pi*z)*mp.exp(-z)*
               (mp.besseli(0,z)-mp.besseli(1,z)))<1/radius
# An exponential can be flat to every order on a narrow sector.
for j in range(-6,7):
    z=mp.mpf(120)*mp.exp(mp.j*mp.pi*j/18)
    for n in range(1,81):
        assert abs(mp.exp(-z))*abs(z)**n <= 2**n * mp.factorial(n)
assert abs(mp.exp(120))>1
print("Both pole cancellations, endpoint factors and narrow-sector checks passed.")
