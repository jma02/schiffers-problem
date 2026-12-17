"""Analytic spot checks for independent interior amplification. Uses mpmath."""
import mpmath as mp

mp.mp.dps = 70


def ball_series(n):
    nu = mp.mpf(n)/2-1
    k = mp.besseljzero(nu+(2 if n == 3 else 1), 1)
    for m in range(6):
        u = m+nu
        J = lambda x: mp.besselj(u, x)
        H = lambda x: J(x)+1j*mp.bessely(u, x)
        # Derivative of the radial Dirichlet combination at r=1.
        slope = k*(mp.diff(J,k)-J(k)*mp.diff(H,k)/H(k))
        assert abs(slope+2j/(mp.pi*H(k))) < mp.mpf('1e-55')
    # The real/imaginary terms before multiplying by i^m have very
    # different sizes. Compute them separately, including the tail.
    cache = {}
    def coeff(m):
        A, B = [], []
        for j in range(26):
            l = m+2*j
            u = l+nu
            if l not in cache:
                cache[l] = mp.besselj(u,k), mp.bessely(u,k)
            J, Y = cache[l]
            c = (u*2**m*mp.rf(nu,m+j)/
                 (mp.factorial(j)*mp.factorial(m)*(J**2+Y**2)))
            A.append(-c*Y)
            B.append(c*J)
        assert min(A+B) > 0
        return mp.fsum(A), mp.fsum(B)
    for m in (50, 73, 100, 141):
        a,b = coeff(m)
        aa,bb = coeff(m+1)
        assert aa/a < 2*k/m
        assert bb/b < 2*k**3/m**3
        leading = (mp.pi*(k/2)**nu/mp.gamma(nu))*(m+nu)*k**m/mp.factorial(m)
        assert abs(a/leading-1) < mp.mpf('0.2')
        assert abs(b/a*mp.gamma(m+nu)*mp.gamma(m+nu+1)/
                   (mp.pi*(k/2)**(2*m+2*nu))-1) < mp.mpf('0.7')
        a2,_ = coeff(m+2)
        assert (m+2)*a2/n < m*a/10
    print("Dimension",n,"radial Wronskians and both Taylor coefficient scales passed")


def signs():
    # If two real row vectors are not positively proportional, the
    # difference of their normalized vectors witnesses opposite signs.
    p = mp.matrix([1,2])
    for t in ['1', '0.1', '1e-20', '0']:
        q = mp.matrix([3,mp.mpf(t)])
        v = p/mp.norm(p)-q/mp.norm(q)
        assert v[0] != 0
        assert mp.fdot(v,p)*mp.fdot(v,q) < 0
    print("Sign comparison including zero singular-value ratio passed")


def rings():
    for n in range(3,9):
        for d in map(mp.mpf, ['0.1','0.02','0.0001']):
            A = mp.mpf(8)
            s = (d/A)**(n-1)
            # Bad ring upper bound relative to one over the width,
            # taking the volume constant over the threshold to be one.
            assert mp.almosteq(s/d**n*d, A**(1-n))
            assert mp.almosteq(1/d, s**(-mp.mpf(1)/(n-1))/A)
    print("Decay scaling passed in dimensions three through eight")


if __name__ == '__main__':
    for n in (3,4,5,6):
        ball_series(n)
    signs()
    rings()
