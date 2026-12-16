"""Check the spherical interface formulas and annular energies. Requires mpmath."""
from mpmath import mp

mp.dps = 70
pi = mp.pi
tol = mp.mpf('1e-48')
count = 0
for n in (2, 3, 4, 5, 8):
    nu = mp.mpf(n-2)/2
    p = n//2 + 1
    area = 2*pi**(mp.mpf(n)/2)/mp.gamma(mp.mpf(n)/2)
    for l in (0, 1, 4, 11):
        m = l+nu
        for j, a in enumerate((mp.mpf('1.43'), mp.mpf('13.6'),
                                mp.besseljzero(m, 1))):
            J = mp.besselj(m, a)
            H = mp.hankel1(m, a)
            dJ = (l/a)*J-mp.besselj(m+1, a)
            dH = (l/a)*H-mp.hankel1(m+1, a)
            lam = 1j*pi*a*J*H/2
            for beta in map(mp.mpf, ('0', '.45', '1200')):
                A = 1/(1+beta*lam)
                B = -1j*pi*a*beta*A*J**2/2
                assert abs(A*J-J-B*H) < tol
                assert abs(dJ+B*dH-A*dJ-beta*A*J) < tol
                assert abs(sum((-beta*lam)**s for s in range(p))
                           + (-beta*lam)**p*A - A) < tol
                if j == 2:
                    assert abs(A-1)+abs(B) < tol
                count += 1
    beta = mp.mpf('2.25')
    a, R = mp.mpf('5.33'), mp.mpf('8.1')
    integral = lambda x,y: (mp.log(y/x) if n == 2 else
                            (x**(2-n)-y**(2-n))/(n-2))
    c = 1/(1+beta*a**(n-1)*integral(a,R))
    assert abs((1-c)*a**(1-n)/integral(a,R)-beta*c) < tol
    for j in (2, 5, 9):
        eta = mp.mpf(10)**(-j)
        b = eta/4
        patch = eta**(n-1)
        target = area/(beta*patch)
        rho = (b*mp.exp(-target) if n == 2 else
               (b**(2-n)+(n-2)*target)**(-mp.mpf(1)/(n-2)))
        assert 0 < rho < b
        assert abs(area/integral(rho,b)/(beta*patch)-1) < tol
print(count, "transmission modes checked, including 60 at Dirichlet roots")
print("Auxiliary profile and energy checks passed in dimensions 2, 3, 4, 5, 8")
