"""Controls for characteristic transport, polynomial sheets and a root on a wall."""

import numpy as np
from scipy.optimize import brentq, linear_sum_assignment
from scipy.special import hankel1, hankel2, hyp0f1, jn_zeros, jv


def volterra_return():
    # A real disk mode is zero on z*w=1. Supply only its z-axis edge.
    k = jn_zeros(0, 1)[0]
    kappa = k*k/4
    previous = None
    for intervals in (48, 96, 192):
        t = np.linspace(0, 1, intervals+1)
        z = np.exp((0.35+0.8j)*t+0.15j*t*t)
        w = 1/z
        dz = (0.35+0.8j+0.3j*t)*z
        dw = -dz/(z*z)
        A = jv(0, k*np.sqrt(z))
        B = np.zeros_like(A)
        B[0] = A[0]
        for i in range(1, len(t)):
            weights = np.full(i+1, 1/intervals)
            weights[[0, -1]] *= 0.5
            j1 = -kappa*(w[i]-1)*hyp0f1(2., -kappa*(z[i]-z[:i+1])*(w[i]-1))
            j2 = -kappa*(z[i]-1)*hyp0f1(2., -kappa*(z[i]-1)*(w[i]-w[:i+1]))
            hist = (weights*dz[:i+1]*j1) @ A[:i+1] + (weights[:-1]*dw[:i]*j2[:-1]) @ B[:i]
            v0_term = A[0]*hyp0f1(1., -kappa*(z[i]-1)*(w[i]-1))
            B[i] = (v0_term-A[i]-hist)/(1+weights[-1]*dw[i]*j2[-1])
        error = max(abs(B-jv(0, k*np.sqrt(w))))
        print(f"Volterra disk edge: {intervals:3d} intervals, error={error:.4e}")
        if previous is not None:
            assert 3.8 < previous/error < 4.2
        previous = error


def cubic_braids():
    # P=z^3-3*z+1.6 has one critical value inside and one outside.
    def loop(center, radius, waypoint):
        initial = np.r_[np.linspace(1, waypoint, 81), np.linspace(waypoint, center+1j*radius, 81)[1:]]
        circle = center+1j*radius*np.exp(2j*np.pi*np.arange(1, 161)/160)
        return np.r_[initial, circle, initial[-2::-1]]

    def permutation(path, reciprocal):
        def roots(t):
            return np.roots([1, 0, -3, 1.6-(1/t if reciprocal else t)])

        start = np.sort_complex(roots(1.))
        labelled = start
        for t in path[1:]:
            new = roots(t)
            cost = abs(labelled[:, None]-new)
            _, cols = linear_sum_assignment(cost)
            assert max(cost[np.arange(3), cols]) < 0.12
            labelled = new[cols]
        return tuple(np.argmin(abs(labelled[:, None]-start), axis=1).tolist())

    inner = loop(-0.4, 0.08, 0.6+0.3j)
    outer = loop(3.6, 0.16, 1.7+0.3j)
    opposite = loop(1/3.6, 0.06, 0.7+0.23j)
    identity = (0, 1, 2)
    rows = []
    for name, p in (("inner", inner), ("outer", outer), ("reciprocal", opposite),
                    ("inner/outer", np.r_[inner, outer[1:]]), ("outer/inner", np.r_[outer, inner[1:]])):
        pair = (permutation(p, False), permutation(p, True))
        rows.append(pair)
        print(f"cubic {name:11s}: z indices={pair[0]}, w indices={pair[1]}")
    assert all(r[0] != identity and r[1] == identity for r in rows[:2])
    assert rows[2][0] == identity and rows[2][1] != identity and rows[3][0] != rows[4][0]


def anchor_shifts():
    kappa = 0.81
    nodes, weights = np.polynomial.legendre.leggauss(32)

    def z(t):
        return t+0.15j*t*t/(1+t)

    def shift(f, b, t):
        s = np.asarray(t)[..., None]*(1+nodes)/2
        dz = 1+0.15j*(1-(1+s)**-2)
        B = np.asarray(b)[..., None]
        j1 = -kappa*B*hyp0f1(2., -kappa*(np.asarray(z(t))[..., None]-z(s))*B)
        return f(t)+t/2*((dz*j1*f(s)) @ weights)

    f = lambda s: np.exp(0.12j*z(s))+0.1*np.cos(0.7*z(s))
    b = lambda s: 0.57+0.9j+0.8/(1+s)**(1/3)
    c = 0.57+0.9j
    t = np.array([0.3, 1., 4., 9.])
    direct = shift(f, b(t), t)
    exact_order = shift(lambda s: shift(f, c, s), b(t)-c, t)
    wrong_order = shift(lambda s: shift(f, b(s)-c, s), c, t)
    err, wrong = max(abs(exact_order-direct)), max(abs(wrong_order-direct))
    assert err < 2e-12 and wrong > 0.03
    print(f"moving-anchor identity: correct error={err:.2e}, reversed error={wrong:.4f}")

    # Quadrature for the exponentially weighted late-time row, not the unweighted integral.
    eta, delta = 0.24, 1/3
    gaps, weights = np.polynomial.laguerre.laggauss(36)
    gaps /= eta
    for end in (1e4, 1e7):
        s = end-gaps
        assert s.min() > end/2
        shift_end = 0.8*end**-delta
        j1 = -kappa*shift_end*hyp0f1(2., -kappa*(z(end)-z(s))*shift_end)
        j2 = -kappa*z(end)*hyp0f1(2., -kappa*z(end)*(shift_end-0.8*s**-delta))
        row1 = weights @ abs((1+0.15j*(1-(1+s)**-2))*j1)/eta
        row2 = weights @ abs(0.8*delta*s**(-1-delta)*j2)/eta
        if end > 1e4:
            assert max(row1/r1, row2/r2) < 0.12
        r1, r2 = row1, row2
        print(f"tail endpoint {end:g}: recentered row={row1:.5f}, bounded-axis row={row2:.5f}")


def cone_and_cusp():
    # The circle of kernel sources includes the limiting root p=1 itself.
    sources = 0.75+0.25*np.exp(2j*np.pi*np.arange(257)/257)
    k = 1.5
    for r in (1e-3, 1e-5, 1e-7):
        y = 1+r*np.exp(0.4j)
        target = 1/np.conj(y**3-1)
        z = (1+target)**(1/3)*np.exp(2j*np.pi/3)
        log_inc = -k*(z+y.conjugate()).imag/2
        arg = k*np.exp(0.5*(np.log(z-sources)+np.log(np.conj(y-sources))))
        log_kernels = np.log(np.max(np.maximum(abs(hankel1(0, arg)), abs(hankel2(0, arg)))))
        print(f"boundary-root r={r:g}: log|plane|={log_inc:.3f}, "
              f"log|conjugate plane|={-log_inc:.3f}, max log|kernel|={log_kernels:.3f}")
        assert log_inc < 0 and -log_inc > log_kernels
    assert -log_inc > 4*log_kernels

    eps = 0.16

    def v(x, y):
        z = complex(x, y)
        return np.sin(k*y)/k+eps*(z**2.5).real*hyp0f1(3.5, -(k*abs(z)/2)**2)

    for x in (0.1, 0.025, 0.00625):
        h = brentq(lambda y: v(x, y), -2*eps*x**2.5, 0., xtol=1e-18)
        ratio = h/x**2.5
        assert abs(v(-x, 0)) < 1e-15 and abs(ratio+eps) < 0.001
        print(f"ramified wall x={x:g}: h/x^(5/2)={ratio:.7f}, expected {-eps}")


if __name__ == "__main__":
    volterra_return()
    cubic_braids()
    anchor_shifts()
    cone_and_cusp()
