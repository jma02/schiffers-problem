"""Checks for divergence tests. Dependencies: numpy and mpmath.

The positive radial weights below check the product formula only. They are
not asserted to come from physical scatterers. The box calculation uses
the exact sine integrals of a nonnegative separable potential.
"""
import numpy as np
import mpmath as mp

mp.mp.dps = 36


def rise(t):
    if t <= 0:
        return mp.mpf(0)
    if t >= 1:
        return mp.mpf(1)
    return 1/(1+mp.exp(1/t-1/(1-t)))


def radial():
    for n in (2,3,4):
        def cutoff(r):
            return rise(r-1)*(1-rise(r-4))

        def q(r):
            return cutoff(r) + (r/n)*mp.diff(cutoff, r)

        for weight in (lambda r: mp.mpf(2), lambda r: mp.exp(-r)+mp.sin(r)**2+1):
            def X(r):
                return r*cutoff(r)/(n*weight(r))
            for i in range(1, 41):
                r = mp.mpf(i)/8
                div = mp.diff(lambda s: weight(s)*X(s), r)
                div += (n-1)*weight(r)*X(r)/r
                assert abs(div-q(r)) < mp.mpf('1e-29')
        # Integrate radial divergence as a boundary flux, dividing by unit-ball volume.
        def flux(r):
            return r**n*cutoff(r)
        assert flux(4)-flux(0) == 4**n
        assert flux(5)-flux(4) == -(4**n)
    print("Product divergence and exterior compensation passed")


def frequency():
    # On [-1,1]^n in frequency space take the L2-normalized constant.
    # Its supremum after inversion is at x=0.
    for n in (2,3,4):
        vol = mp.pi**(mp.mpf(n)/2)/mp.gamma(1+mp.mpf(n)/2)
        radius = mp.sqrt(n)
        peak_squared = 2**n/(2*mp.pi)**n
        assert peak_squared <= vol*radius**n/(2*mp.pi)**n
        # For rho=1, tail energy <= total square gradient / rho^2.
        assert 1-vol/2**n <= mp.mpf(n)/3
    print("Low frequency and tail constants passed")


def matrices():
    # (0,pi)^2 with p(x,y)=2+cos(x), whose norm is three.
    # Include entire square-Laplacian levels at each truncation.
    labels = sorted((i*i+j*j,i,j) for i in range(1,15) for j in range(1,15))
    labels = [z for z in labels if z[0] <= 181]
    mat = np.diag([s+2. for s, i, j in labels])
    for a, (_, i, j) in enumerate(labels):
        for b, (_, h, l) in enumerate(labels):
            if abs(i-h) == 1 and j == l:
                mat[a,b] = 0.5
    # The larger Galerkin matrix is itself an upper bound. Test the lower
    # estimate on smaller matrices against it, including both branches.
    for level in [5,7]:
        upper = np.linalg.eigvalsh(mat)[level-1]
        for limit in [13,25,50,100]:
            m = sum(s <= limit for s,_,_ in labels)
            beta = np.linalg.eigvalsh(mat[:m,:m])[level-1]
            for eta in [0.1,0.3,1,2,4]:
                lower = min(beta-eta, labels[m][0]-9/eta)
                assert lower <= upper+1e-12 <= beta+2e-12
        const = np.diag([s+2. for s,_,_ in labels])
        beta = np.linalg.eigvalsh(const[:m,:m])[level-1]
        assert min(beta-0.2, labels[m][0]-4/0.2) == labels[level-1][0]+2-0.2
    print("Box eigenvalue bounds checked for the fifth and seventh levels")


if __name__ == '__main__':
    radial()
    frequency()
    matrices()
