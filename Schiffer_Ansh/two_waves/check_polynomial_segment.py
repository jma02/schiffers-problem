"""Checks for the polynomial segment argument. Requires mpmath."""
from mpmath import mp
mp.dps = 55
a = mp.mpf("2.3")
i = mp.j
Z = lambda q: a*(q+1/q)/2
Zp = lambda q: a*(1-1/q**2)/2
u = lambda q: mp.exp(i*Z(q)/2)
A = lambda q: u(q)*u(1)
B = lambda q,r: u(q)*u(r)
R = lambda q: B(q,q)
integral = lambda l,r: mp.quad(lambda q: u(q)*Zp(q), [l,r])

# Exact even plane field, beta=0. Check both orientations of the triangle.
for q,r in [(mp.mpc(3,1),mp.mpc(2,.4)),(mp.mpc(2,.4),mp.mpc(3,1))]:
    assert abs(B(q,r)-(R(r)+A(q)-A(r)-integral(r,q)*integral(1,r)/4))<mp.mpf("1e-49")
    assert abs(mp.diff(R,q)-2*mp.diff(A,q)+Zp(q)*u(q)*integral(1,q)/2)<mp.mpf("1e-49")
print("Both triangles and the diagonal derivative passed")

# A harmonic test of the Robin sign. R(s)=cosh(2s), beta=cosh(s)^2.
# Let T(s,t) = H(s)+H(t). Check the two derivative identities on t=-s.
def H(s):
    return (mp.cosh(2*s)/2 + mp.sinh(2*s)/8 +
            mp.sinh(4*s)/32 + s/8)
for s in (mp.mpc(1,1),mp.mpc(.5,-2),mp.mpc(0,1)):
    r = H(s)+H(-s)
    assert abs(r-mp.cosh(2*s))<mp.mpf("1e-50")
    assert abs(mp.diff(H,s)+mp.diff(H,-s)-mp.cosh(s)**2*r)<mp.mpf("1e-50")
    assert abs(mp.diff(H,s)-mp.diff(H,-s)-2*mp.sinh(2*s))<mp.mpf("1e-50")
print("Polynomial Robin derivative signs passed")

# Sector used to integrate back from a far terminal constraint.
# q'=e^(i*pi/d), coefficient q^(d-1). At radius R turn inward
# along a chord to half that radius slightly off the initial ray.
for d in (2,3,5,11,20):
    angle = mp.pi/d
    h = mp.exp(i*angle)
    assert mp.re(h**d)<-mp.mpf(".99")
    for diff in (-mp.mpf(".25")/d,0,mp.mpf(".25")/d):
        v = mp.exp(i*(angle+diff))/2-h
        for k in range(41):
            point = h + v*k/40
            assert mp.re(point**(d-1)*v)>0
    # Exact scalar model y' - t^(d-1)y = 1. Choose the initial
    # value making y(N)=0. All y(t) for t>=1 satisfy |y|<=t^(1-d).
    for t in (1,2):
        # Set u=(s^d-t^d)/d in the integral from t to N=3.
        x = mp.mpf(t)
        top = (3**d-x**d)/d
        val = mp.quad(lambda u: mp.exp(-u)*(x**d+d*u)**(1/mp.mpf(d)-1),
                      [0,min(top,mp.mpf(20)),top])
        assert 0<val<=x**(1-d)
print("Backward integration and the inward sectors passed")

# Normalized P(t)=2t^2, whose root at zero can occur at a node.
for n in (9,31,101):
    theta = [mp.pi*j/n for j in range(n+1)]
    centers = [a*mp.cos((theta[j]+theta[j+1])/2) for j in range(n)]
    prim = lambda t: (t+mp.sin(2*t)/2)/mp.pi
    weights = [prim(theta[j+1])-prim(theta[j]) for j in range(n)]
    assert min(weights)>0 and abs(sum(weights)-1)<mp.mpf("1e-50")
    b = a/(4*n*n)
    assert min(centers[j]-centers[j+1] for j in range(n-1))>2*b
    for M in (1,mp.mpf(n)/2):
        log_ratios = [2*mp.pi/(M*p) for p in weights]
        assert min(log_ratios)>mp.log(2)
        assert abs(sum(2*mp.pi/l for l in log_ratios)-M)<mp.mpf("1e-48")
    err=abs(sum(p*(x/a)**2 for p,x in zip(weights,centers))-mp.mpf(".75"))
    print("N",n,"second moment error",mp.nstr(err,6))
    assert err<2/n**2
