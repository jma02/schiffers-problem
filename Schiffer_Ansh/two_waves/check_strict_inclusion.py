"""Tests for opposite-waves-force-strict-inclusion.md. Requires mpmath."""
import mpmath as mp


def reflected():
    count = 0
    with mp.workdps(65):
        for kap in (mp.mpf('.4'), mp.mpf('2.1')):
            for skew in (mp.mpf('-.13'), 0, mp.mpf('.07')):
                for a in (mp.mpf('.01'), mp.mpf('1e-5'), mp.mpf('1e-10')):
                    def F(u):
                        return -kap*u*u/2 + skew*a*u**3

                    slope = a*mp.diff(F, -1)
                    beta = slope/mp.sqrt(1+slope**2)
                    curv = -mp.diff(F, -1, 2)/(1+slope**2)**mp.mpf('1.5')
                    rx = 1-2*beta**2
                    ry = 2*slope/(1+slope**2)
                    for V in (mp.mpf('1e-12'), mp.mpf('.002'), mp.mpf('.6'), 1/rx):
                        X = -1 + V*rx
                        Y = F(-1) + V*ry/a
                        height = (Y-F(X))/(kap*V)
                        assert mp.mpf('.8') < height < mp.mpf('1.7')

                        def phase(w):
                            D = (Y-F(X-V*w))/V
                            return D**2/(mp.sqrt(w*w+(a*D)**2)+w)

                        assert abs(mp.diff(phase, rx)) < mp.mpf('1e-40')
                        dd = mp.diff(phase, rx, 2)
                        predicted = (beta/a)**2*(1+slope**2)*(1+2*curv*a*V/beta)
                        assert abs(dd/predicted-1) < mp.mpf('1e-40')
                        amplitude = mp.diff(F, -1)/mp.sqrt(dd)
                        assert mp.mpf('.2') < (1-amplitude)/V < mp.mpf('1.2')
                        count += 1
    print("Reflected geometry, Hessian and modulus gap:", count)


def cancellation():
    with mp.workdps(45):
        for kap in (mp.mpf('.2'), mp.mpf('1.3'), mp.mpf('4.')):
            def root(eta):
                rad = mp.sqrt(eta**2+4*kap**2)
                return 2*kap/(rad-eta) if eta < 0 else (rad+eta)/(2*kap)

            def amplitude(eta):
                return 2*mp.diff(root, eta)

            for eta in (-2, -1, 0, 1, 2):
                w = root(eta)**2
                assert abs(kap**2*(w+2+1/w)/2 - 2*kap**2 - eta**2/2) < mp.mpf('1e-38')
                assert mp.almosteq(amplitude(eta)+amplitude(-eta), 2/kap)
            for degree in (2, 4, 6, 8):
                assert abs(mp.diff(amplitude, 0, degree)) < mp.mpf('1e-32')
        for n in (3, 12, 24, 45):
            lam = mp.mpf(10)**n
            for b in (mp.mpf('.2'), mp.mpf('1.'), mp.mpf('2.')):
                V = b/mp.root(lam, 3)**2
                mu = lam*V
                assert mp.almosteq(1/(mu**2*V), 1/b**3)
    print("Quadratic phase, even derivatives and borderline scale passed")


if __name__ == "__main__":
    reflected()
    cancellation()
