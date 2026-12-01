"""Check wall conormal magnitudes and stationary phases for the paper's Figure 1."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import hankel1

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'numerics'))
from finite_list_setup_field import _solve, setup_boundary


def wall_conormal(angles, sources, weights):
    x, y = setup_boundary(angles)
    # Fourier differentiation is exact up to rounding for this trigonometric wall.
    orders = np.fft.fftfreq(len(angles), d=1/len(angles))
    dx = np.fft.ifft(1j * orders * np.fft.fft(x)).real
    dy = np.fft.ifft(1j * orders * np.fft.fft(y)).real
    normals = np.column_stack((dy, -dx)) / np.hypot(dx, dy)[:, None]
    offsets = np.column_stack((x, y))[:, None, :] - sources
    distances = np.linalg.norm(offsets, axis=2)
    projections = np.einsum('ijk,ik->ij', offsets, normals) / distances
    incident = 1j * normals[:, 0] * np.exp(1j * x)
    return incident - 0.25j * (hankel1(1, distances) * projections) @ weights


def phase_turns(angles, q):
    modes = np.fft.fftfreq(len(angles), d=1/len(angles))
    derivative = np.fft.ifft(1j * modes * np.fft.fft(q))
    speed = (q.conjugate() * derivative).imag / np.abs(q)**2
    following = np.roll(speed, -1)
    changes, = np.where(speed * following < 0)
    fraction = speed[changes] / (speed[changes] - following[changes])
    return np.rad2deg(angles[changes] + fraction * (angles[1] - angles[0]))


if __name__ == '__main__':
    angles = np.arange(1440) * (2 * np.pi / 1440)
    previous = None
    for count, scale, shift, wall_shift in [(120, .80, .15, .27), (200, .82, .05, .12), (260, .84, .11, .19)]:
        sources, weights = _solve(setup_boundary, count, scale, shift, wall_shift)
        q = wall_conormal(angles, sources, weights)
        print(f'{count} sources, sampled |q| in [{np.abs(q).min():.9f}, {np.abs(q).max():.9f}]')
        print('sign changes of phase derivative, wall parameter in degrees:', np.round(phase_turns(angles, q), 3))
        if previous is not None:
            print(f'maximum complex change from previous solve {np.max(np.abs(q - previous)):.3g}')
        previous = q
