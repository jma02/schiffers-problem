"""Local checks for continuation-across-one-inner-arc.md, standard library."""
from cmath import exp
from math import cos, sin, pi, prod


def edge():
    # The zero at zv=a^2 gives Phi_z + S'(z) Phi_v = 0.
    # Use the radial derivative 1 and arbitrary splits between
    # history increments and trial partials.
    a = 19.909881309465794
    for t in [0, .005, -.03, .01-.006j]:
        z, v = a*exp(1j*t), a*exp(-1j*t)
        dv = -a*a/z**2
        for m in (1, -1, 20, -20):
            dz_phi = v/(2*a)*(z/a)**m
            dv_phi = z/(2*a)*(z/a)**m
            assert abs(dz_phi + dv*dv_phi) < 1e-13
            for horiz, vert in ((1+2j, .3j), (-2j, 4), (0, 0)):
                dx, dy = dz_phi-horiz, dv_phi-vert
                # Equation (3) with the kernel at the moving zero.
                beta = -horiz-dx-dv*dy
                assert abs(beta-dv*vert) < 1e-13
    print("Inner zero and derivative splits checked for all four signed rows")


def moments():
    # Sample trig polynomials. The positive weight contributes an
    # extra frequency, but no extra sign changes. The signed absolute
    # product is itself a trig polynomial, so quadrature is exact
    # apart from rounding even for roots much closer than the mesh.
    angles = [2*pi*k/512 for k in range(512)]
    points = [exp(1j*t) for t in angles]
    for roots in ([], [.3, .3+1e-10], [.2, .5, 1.2, 4.7],
                  [.3, .3+1e-9, .3+2e-9, .8, .81, 4.5]):
        m = len(roots)
        nodes = [exp(1j*r) for r in roots]
        f = [(1+.8*cos(37*t))*prod(sin((t-r)/2) for r in roots)
             for t in angles]
        fP = [v*prod(z-w for w in nodes) for v, z in zip(f, points)]
        mass = sum(map(abs, fP))/len(points)
        signed = sum(v*z**(-m//2) for v, z in zip(fP, points))/len(points)
        assert abs(mass-abs(signed)) < 1e-12
        data = [sum(v*z**k for v, z in zip(f, points))/len(points)
                for k in range(73+m)]
        for w in nodes:
            data = [b-w*a for a, b in zip(data, data[1:])]
        for k, v in enumerate(data):
            direct = sum(val*z**k for val, z in zip(fP, points))/len(points)
            assert abs(v-direct) < 2e-12
            assert abs(v) <= mass+2e-12
        print("Checked", m, "sign changes and", len(data), "shifted moments")


if __name__ == "__main__":
    edge()
    moments()
