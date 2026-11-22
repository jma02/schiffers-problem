"""Certify the artificial anisotropy of the finite-receiver estimate on a ball."""
from math import prod
from pathlib import Path
import sys

try:
    from flint import acb, arb, ctx
except ImportError:
    root = next(p for p in Path(__file__).resolve().parents if (p / ".publication").is_dir())
    sys.path.insert(0, str(root / ".publication" / "beam-validation-deps"))
    from flint import acb, arb, ctx


def far_ball(z, direction, orders=15):
    previous, current = arb(0), arb(1)
    result = acb(0)
    for ell in range(orders + 1):
        order = arb(ell) + arb(1)/2
        regular = z.bessel_j(order)
        outgoing = acb(regular, z.bessel_y(order))
        result += (2*ell+1) * current * regular / outgoing
        previous, current = current, ((2*ell+1)*direction*current-ell*previous)/(ell+1)
    # The omitted terms of F/a are bounded by
    # sum_{l>N} z^{2l}/[(2l-1)!!]^2, since |P_l| <= 1.
    coefficient = prod(range(1, 2*orders+2, 2))
    tail = z**(2*orders+2) / coefficient**2 / (1-(z/(2*orders+3))**2)
    error = arb(0, tail)
    return acb(0, 1)*result/z + acb(error, error)


def main():
    ctx.prec = 480
    for digits in (1, 2, 4, 8):
        z = arb(10)**(-digits)
        parallel = far_ball(z, 1)
        backward = far_ball(z, -1)
        transverse = far_ball(z, 0)
        log_difference = (abs(parallel)*abs(backward)/abs(transverse)**2).log()/2
        anisotropy = -2*log_difference/z**4
        phase_dipole = (parallel/backward).arg()/(2*z**3)
        assert abs(anisotropy-arb(2)/3) < 3*z**2
        assert abs(phase_dipole-1) < 3*z**2
        print(f"ka=1e-{digits}: scaled phaseless anisotropy {float(anisotropy):.12g}, "
              f"scaled phase dipole {float(phase_dipole):.12g}")


if __name__ == "__main__":
    main()
