"""Numerical check of the forced rim lift on a translated sound-soft disk."""

import numpy as np
from scipy.special import h1vp, hankel1, jv, jvp

RADIUS = 4.0
CENTER = 0.60 - 0.40j
DIRECTION = np.exp(0.37j)
RIM = 6.2
INNER, OUTER = 4.9, 5.6
MODES = np.arange(-16, 17)
ORDERS = np.abs(MODES)
ANGLES = np.arange(256) * (2 * np.pi / 256)
FRAMES = np.exp(1j * ANGLES)
STEP = 0.001


def total(r):
    """Plane plus exact disk partial waves, expanded about the translated center."""
    x = r * FRAMES
    interior_angles = np.angle(x - CENTER)
    distance = np.abs(x - CENTER)
    disk_modes = np.arange(-38, 39)
    orders = np.abs(disk_modes)
    incident_phase = np.exp(1j * (DIRECTION.conjugate() * CENTER).real)
    local_coeff = -(incident_phase * 1j**orders * DIRECTION**(-disk_modes)
                    * jv(orders, RADIUS) / hankel1(orders, RADIUS))
    wave = hankel1(orders[:, None], distance) * np.exp(
        1j * disk_modes[:, None] * interior_angles
    )
    return np.exp(1j * (DIRECTION.conjugate() * x).real) + local_coeff @ wave


def coefficients(data):
    return (np.fft.fft(data) / len(data))[MODES]


def phases(modes):
    reflected = np.conj(modes[::-1])
    return np.stack(((modes + reflected) / 2, (modes - reflected) / (2j)))


def cutoff(r):
    t = (r - INNER) / (OUTER - INNER)
    if t <= 0:
        return 0., 0., 0.
    if t >= 1:
        return 1., 0., 0.
    h = OUTER - INNER
    return (t**3 * (10 - 15*t + 6*t*t), 30*t*t*(1-t)**2 / h,
            60*t*(1-t)*(1-2*t) / h**2)


def check(low_cutoff=None):
    assert INNER > RADIUS + abs(CENTER)
    rim_field = coefficients(total(RIM))
    incid = np.exp(1j * RIM * (DIRECTION.conjugate() * FRAMES).real)
    outgoing = coefficients(total(RIM) - incid) / hankel1(ORDERS, RIM)
    lift_coeff = rim_field / jv(ORDERS, RIM)

    use_outgoing = np.zeros(len(MODES), dtype=bool) if low_cutoff is None else ORDERS <= low_cutoff
    incident_coeff = 1j**ORDERS * DIRECTION**(-MODES)

    def lift(r, derivative=False):
        j = jvp(ORDERS, r) if derivative else jv(ORDERS, r)
        h = h1vp(ORDERS, r) if derivative else hankel1(ORDERS, r)
        return np.where(use_outgoing, incident_coeff*j + outgoing*h, lift_coeff*j)

    def correction(r):
        return coefficients(total(r)) - cutoff(r)[0] * lift(r)

    def derivatives(r):
        f0 = correction(r)
        m2, m1, p1, p2 = [correction(r + j*STEP) for j in (-2, -1, 1, 2)]
        return ((m2 - 8*m1 + 8*p1 - p2) / (12*STEP),
                (-m2 + 16*m1 - 30*f0 + 16*p1 - p2) / (12*STEP**2))

    q_wronskian = 2j * outgoing / (np.pi * RIM * jv(ORDERS, RIM))
    q_wronskian[use_outgoing] = 0
    q_difference = phases(derivatives(RIM)[0] - q_wronskian)
    q_error = np.max(np.abs(q_difference), axis=1)
    g_error = np.zeros(2)
    for r in (5.04, 5.23, 5.41):
        _, first, second = cutoff(r)
        g_lift = (second + first/r)*lift(r) + 2*first*lift(r, derivative=True)
        wr, wrr = derivatives(r)
        g_difference = -wrr - wr/r + (MODES**2/r**2 - 1) * correction(r) - g_lift
        g_error = np.maximum(g_error, np.max(np.abs(phases(g_difference)), axis=1))
    print('Regular comparison' if low_cutoff is None else f'Outgoing comparison through order {low_cutoff}')
    print(f'Maximum rim conormal errors for the real and imaginary phases are {q_error}.')
    print(f'Maximum cutoff forcing errors for the two phases are {g_error}.')
    assert max(q_error) < 5e-10 and max(g_error) < 5e-8


if __name__ == '__main__':
    check()
    check(low_cutoff=4)
