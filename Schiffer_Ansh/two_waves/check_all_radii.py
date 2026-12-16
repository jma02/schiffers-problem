"""Checks for all-radii-for-two-waves.md. Requires mpmath."""
import mpmath as mp


def radial(c, m):
    J = mp.besselj(m, c)
    H = mp.hankel1(m, c)
    K = mp.hankel2(m, c)
    B = mp.mpc(2, -5)
    C = mp.mpc(-1, 1)
    A = -(B*J+C*K)/H
    Jp = m*J/c-mp.besselj(m+1, c)
    Hp = m*H/c-mp.hankel1(m+1, c)
    Kp = m*K/c-mp.hankel2(m+1, c)
    observed = B*Jp+A*Hp+C*Kp
    expected = -2j*(B+2*C)/(mp.pi*c*H)
    assert abs(observed-expected) < mp.mpf("1e-52")*abs(expected)


def leading(angles, s, m):
    return sum((z+(-1)**m*mp.conj(z))*mp.exp(-1j*m*a)
               for a, z in zip(angles, s))


def test_directions():
    # Orthogonal coefficient vectors in C^2 with its real structure.
    a, b = (1, 1j), (1j, -1)
    angles = [mp.mpf(0), mp.pi/3]
    # The vectors are dependent over C but independent over R.
    # Doubling the list of frequencies detects this distinction.
    rows = [[leading(angles, s, m) for s in (a, b)] for m in range(6)]
    gram = mp.matrix(rows).H*mp.matrix(rows)/6
    assert mp.norm(gram-4*mp.eye(2)) < mp.mpf("1e-60")
    opposite = [mp.mpf(0), mp.pi]
    for v in [(1, -1), (1j, 1j)]:
        assert max(abs(leading(opposite, v, m))
                   for m in range(12)) < mp.mpf("1e-60")


if __name__ == "__main__":
    mp.mp.dps = 80
    for radius in (25, 32, 50):
        for order in (0, 1, 20, 30):
            radial(mp.mpf(radius), order)
    test_directions()
    print("Real derivative formulas and direction tests passed.")
