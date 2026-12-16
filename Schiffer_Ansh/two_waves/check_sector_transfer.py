"""Radius factors in the sector pairing. Requires mpmath."""
import mpmath as mp


def verify(a, b, m):
    def u(x, y):
        return (mp.besselj(m, x)*mp.bessely(m, y) -
                mp.bessely(m, x)*mp.besselj(m, y))
    # L=1 at a, 0 at b. R=0 at a, 1 at b.
    L = lambda x: u(x, b)/u(a, b)
    R = lambda x: u(a, x)/u(a, b)
    left = a*mp.diff(R, a)
    right = -b*mp.diff(L, b)
    assert abs(left-right) < mp.mpf("1e-38") and left > 0
    for t in (a+(b-a)/3, b-(b-a)/4):
        # Test the same transfer using a moving edge on either side.
        D = mp.diff(lambda x: u(t, x)/u(t, b), t)
        E = -mp.diff(lambda x: u(x, t)/u(a, t), t)
        assert abs(t*L(t)*D-right) < mp.mpf("1e-38")
        assert abs(t*R(t)*E-left) < mp.mpf("1e-38")


if __name__ == "__main__":
    mp.mp.dps = 50
    for m in ("1.5", "3.25", "20.5", "45.25"):
        verify(mp.mpf("31.82"), mp.mpf("32.18"), mp.mpf(m))
    print("Both sector orientations and moving edges passed.")
