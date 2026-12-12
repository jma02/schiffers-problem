"""Reproducible controls, separate from the proof inequalities in verify.py."""
from contextlib import redirect_stdout
from io import StringIO
import unittest
from unittest.mock import patch

from flint import acb, arb, ctx
import verify


class ControlTests(unittest.TestCase):
    def test_kernel_encloses_direct_value(self):
        """Points near the small-distance branch and several Taylor bin edges."""
        with ctx.workprec(192):
            r = arb(0, "1e-27")
            for t in ("0.0981", "0.999", "1", "1.00001", "1.03124999",
                      "1.03125", "34.223", "82.34375", "103.9999"):
                with self.subTest(distance=t):
                    d = arb(t)
                    val = verify.kernel(d, acb(r, r))
                    self.assertTrue(val.overlaps(verify.H(d, 0)))

    def test_center_collision_rejected(self):
        with ctx.workprec(144):
            with self.assertRaisesRegex(ArithmeticError, "Separation"):
                verify.exact_matrix(
                    [(35 * 2**48, 0)] * 2, 1, arb(10), arb(34), arb(52),
                    arb(".098"), [arb(1)] * 3
                )

    def test_corrupt_witness_rejected(self):
        """An approximate inverse or illumination may not be trusted blindly."""
        witnesses = verify.finite_witnesses

        def corrupt(*args):
            c, B, R = witnesses(*args)
            c[0] += 1e-4
            return c, B, R

        with patch.object(verify, "finite_witnesses", corrupt):
            with redirect_stdout(StringIO()):
                with self.assertRaisesRegex(ArithmeticError, "Coupled residual"):
                    verify.verify(500, 2)


if __name__ == "__main__":
    unittest.main()
