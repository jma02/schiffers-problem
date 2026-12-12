"""Checks for unrestricted-planar-enclosure.md. Requires mpmath."""

from functools import lru_cache
import mpmath as mp


@lru_cache(maxsize=None)
def min_classes(length):
    """Minimum number of monochromatic blocks of a noncrossing partition.

    In an alternating word, successive indices in the first block
    differ by an even number. Every intermediate gap is partitioned
    independently. Start the suffix with the next member of the
    first block and merge its class with that of the initial point.
    """
    if length <= 1:
        return length
    ans = 1 + min_classes(length - 1)
    for step in range(2, length, 2):
        ans = min(ans, min_classes(step-1) + min_classes(length-step))
    return ans


def disk_flux():
    # Exterior Dirichlet disk in the scaled variables. Test both
    # the radial flux and the coefficient identity, mode by mode.
    mp.mp.dps = 38
    worst = 0
    for n in (0, 1, 3, 8, 16):
        b = mp.exp(1j * n * mp.mpf('0.43'))
        a = -b * mp.besselj(n, 2)/mp.hankel1(n, 2)
        u = lambda r: b*mp.besselj(n, r) + a*mp.hankel1(n, r)
        for r in (4, 8):
            flux = 2*mp.pi*r*mp.im(mp.conj(u(r))*mp.diff(u, r))
            identity = 4*(abs(a)**2 + mp.re(a*mp.conj(b)))
            worst = max(worst, abs(flux), abs(identity), abs(flux-identity))
            # A pure outgoing mode has positive flux four. This
            # also checks the normalization when no cancellation occurs.
            wave = lambda x: mp.hankel1(n, x)
            outgoing = 2*mp.pi*r*mp.im(mp.conj(wave(r))*mp.diff(wave, r))
            assert abs(outgoing-4) < mp.mpf('1e-29')
            ratio = abs(mp.hankel1(n+1, r) / mp.hankel1(n, r))
            if n:
                assert max(1, 2*n/r-1) <= ratio <= 2*n/r+1
    print("Maximum disk flux residual", mp.nstr(worst, 4))
    assert worst < mp.mpf('1e-29')


if __name__ == "__main__":
    for m in range(1, 101):
        assert min_classes(2*m) == m+1
    print("Alternating noncrossing partition count passed for 2 through 200 points.")
    disk_flux()
