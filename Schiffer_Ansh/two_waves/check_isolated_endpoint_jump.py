"""Check the local jump in Section 5 using a logarithmic density.

Run with Python 3 and mpmath. This is a contour calculation with a
multivalued density, independent of the boundary value problem.
"""
import mpmath as mp

mp.mp.dps = 55
i = mp.j
tau = 2*mp.pi*i
hole = mp.mpc("0.45", "0.7")
r = mp.mpf("0.08")
z0 = -r
f0 = mp.log(-hole)


def increment(path, a):
    """Integral of dx/(x-a) on a polygon avoiding a."""
    return sum(mp.log((q-a)/(p-a)) for p, q in zip(path, path[1:]))


# The first and last segments meet only the endpoint disks. The two
# diagonals of the middle portion cross away from the hole.
paths = [
    [0, 1],
    [0, 0.3, 0.8+1.2*i, 0.1+1.2*i, 0.9+0.1*i, 1],
    [0, 0.3, 1.4+0.2*i, 1.2+1.5*i, -0.5+1.3*i, -0.3-0.3*i,
     1.3-0.2*i, 1.4+0.5*i, 1],
]


def check(path, sheet):
    # C(z)=integral f(x)/(x-z) dx, f(x)=log(x-hole) on the path.
    # Differentiate in z and integrate by parts in x. Only the two
    # endpoint values and the logarithmic increments are needed.
    start = f0+sheet*tau
    delta = increment(path, hole)
    end = start+delta
    kernel = increment(path, z0)

    def derivative(t):
        z = z0*mp.exp(tau*t)
        # Continued integral dx/(x-z) along the fixed path. The log of
        # -z makes a full turn while the log of 1-z makes none.
        k = kernel+mp.log((1-z)/(1-z0))-tau*t
        return ((k-delta)/(z-hole)-end/(1-z)-start/z)*tau*z

    jump = mp.quad(derivative, [0, 0.25, 0.5, 0.75, 1])
    expected = -tau*(start+mp.log((z0-hole)/(-hole)))
    return abs(jump-expected)


errors = [check(path, sheet) for path in paths for sheet in (-2, 0, 1)]
print("Largest error in nine jump checks", mp.nstr(max(errors), 5))
assert max(errors) < mp.mpf("1e-45")
