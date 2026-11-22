"""Check the exact real-field example accompanying the planar contact lemma."""

import math


def main():
    # u = cos(x) + 2 cos(y), k = 1.  Both f = 0 and the f below are
    # Neumann curves of this same real solution near their point of tangency.
    for scale in (0.25, 1.0, 3.0):
        residuals = []
        for index in range(1, 101):
            x = 0.2 * index / 100
            t = math.tan(x / 2)
            p = scale * t**2
            y = 2 * math.atan(p)
            slope = 2 * scale * t * (1 + t**2) / (1 + p**2)
            u_x = -math.sin(x)
            u_y = -2 * math.sin(y)
            residuals.append(abs(u_y - slope * u_x))
            assert math.cos(x) + 2 * math.cos(y) > 0
            assert u_x < 0
        print(f"C={scale:g}, maximum unnormalized Neumann residual={max(residuals):.3e}")
        assert max(residuals) < 1e-14


if __name__ == "__main__":
    main()
