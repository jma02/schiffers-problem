"""High-precision Kress test of a short inward path on the unmodified k=16 oval.

Arb encloses the discrete system; spatial discretization and continuation
tails are compared experimentally here. This is not a continuum certificate.
"""
from math import pi
import sys
import numpy as np
from flint import acb, acb_mat, arb, ctx


def cis(x):
    return acb(0,x).exp()


def coefficients(n, precision):
    ctx.prec = precision
    P=arb.pi()
    harmonics = [arb(r)*cis(arb(a)) for r,a in
                 [(".32",".22"),(".16",".85"),(".045","-.41")]]
    t = [cis(2*P*j/n) for j in range(n)]
    z = [2*w+sum(a*w.conjugate()**j for j,a in enumerate(harmonics,1)) for w in t]
    speed = [abs(2*w-sum(j*a*w.conjugate()**j for j,a in enumerate(harmonics,1))) for w in t]
    log_weights = [a.real/n for a in acb.dft([acb(-2*P/min(j,n-j)) if j else acb(0)
                                                for j in range(n)])]
    sine_log=[arb(0)]+[(4*(P*j/n).sin()**2).log() for j in range(1,n)]
    matrix=acb_mat(n,n)
    for j in range(n):
        diagonal = acb(-((8*speed[j]).log()+arb.const_euler())/(2*P),arb(1)/4)
        matrix[j,j]=2*P/n*diagonal-log_weights[0]/(4*P)
        for h in range(j):
            sep=16*abs(z[j]-z[h])
            J,Y=sep.bessel_j(0),sep.bessel_y(0)
            regular=acb(-Y/4 + J*sine_log[j-h]/(4*P),J/4)
            a=2*P/n*regular-J*log_weights[j-h]/(4*P)
            matrix[j,h]=a
            matrix[h,j]=a
    rhs=acb_mat([[cis(16*w.real)] for w in z])
    q=matrix.solve(rhs)
    return np.array([complex(x/n) for x in acb.dft([q[j,0] for j in range(n)])])


a=np.array([.32*np.exp(.22j),.16*np.exp(.85j),.045*np.exp(-.41j)])
roots=np.roots([2,0,-a[0],-2*a[1],-3*a[2]])


def curve(w):
    return 2*w+sum(b*w**(-j) for j,b in enumerate(a,1))


def jzero_squared(t):
    v=np.ones_like(t)
    total=v.copy()
    for i in range(1,80):
        v *= -t/(4*i*i)
        total += v
        if np.max(abs(v))<1e-20: break
    return total


def path_values(coef, root, order, points, quadrature):
    angle=np.angle(root)
    ss=np.linspace(0,np.log(abs(root)),points)[:,None]
    v,weights=np.polynomial.legendre.leggauss(quadrature)
    t=np.exp(1j*angle+ss)
    tv=np.exp(1j*angle+ss*v)
    reflected=np.exp(1j*angle-ss*v)
    b=curve(t)
    kernel=jzero_squared(16**2*(b-curve(tv))*np.conj(b-curve(reflected)))
    ns=np.arange(-order,order+1)
    q=np.polynomial.polynomial.polyval(tv,coef[ns % len(coef)])*tv**(-order)
    return (q*kernel)@(weights/2)


def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 256
    precision=int(sys.argv[2]) if len(sys.argv)>2 else 224
    q=coefficients(n,precision)
    for root in sorted(roots,key=abs,reverse=True)[:2]:
        for cutoff in sorted({min(n//2-2,d) for d in (64,80,96,112,128,144)}):
            path=path_values(q,root,cutoff,257,64)
            cmin=np.argmin(abs(path))
            print(f"N={n} bits={precision} critical={root:.8f} modes={cutoff} "
                  f"wall={path[0]:.8f} end={path[-1]:.8f} "
                  f"min={abs(path[cmin]):.8f} at_fraction={cmin/256:.5f}",flush=True)


if __name__=="__main__": main()
