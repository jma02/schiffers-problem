"""Exploratory sign counts. This is not a certificate of a zero count.
Requires python-flint and numpy. Finite Fourier series sampled on a mesh.
"""

from flint import arb, acb, ctx
import numpy as np

ctx.prec = 128
N = 4096
radius = arb("34.470972331")
data = np.zeros(N, dtype=complex)
for j in range(140):
    h = complex(acb(radius.bessel_j(j), radius.bessel_y(j)))
    data[j] = data[-j] = (1j)**(j-1) / h
g = np.fft.fft(data)
phases = np.exp(1j*(np.arange(35)+.17)*np.pi/35)[:, None]


def counts(v):
    u = (phases*v).real
    return np.count_nonzero(u*np.roll(u, 1, axis=-1) < 0, axis=-1)


print("single", counts(g).min(), counts(g).max())
print("angle, sampled minimum and maximum for equal amplitudes")
for deg in range(0, 181, 15):
    g2 = np.roll(g, round(deg*N/360))
    values = np.array([counts(g+np.exp(1j*q)*g2)
                       for q in np.arange(31)*2*np.pi/31])
    print(deg, values.min(), values.max())

print("angle and sampled minimum for varying amplitudes")
for deg in [60, 120, 135, 150, 165, 180]:
    g2 = np.roll(g, round(deg*N/360))
    minimum = min(int(counts(g+t*np.exp(1j*q)*g2).min())
                  for q in np.arange(24)*2*np.pi/24
                  for t in [.1, .3, .5, .8, 1, 1.5])
    print(deg, minimum)
