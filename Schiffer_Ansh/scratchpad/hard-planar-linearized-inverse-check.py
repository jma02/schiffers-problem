"""Test recovery of a hard disk's normal velocity from its linearized boundary load."""

from math import pi, sqrt
import numpy as np

from hard_disk_test import derivative, j, y


def check(radius, nodes=512, modes=38):
    # k=1, incidence in the positive x direction and transverse direction e_y.
    theta = np.arange(nodes) * (2*pi/nodes)
    f = np.zeros(nodes, complex)
    fs = np.zeros_like(f)
    fss = np.zeros_like(f)
    far = np.zeros_like(f)
    for n in range(modes+1):
        dj = derivative(j, n, radius)
        dh = complex(dj, derivative(y, n, radius))
        factor = 1 if n == 0 else 2
        c = factor * 1j**n * 2j/(pi*radius*dh)
        f += c*np.cos(n*theta)
        fs -= (n/radius)*c*np.sin(n*theta)
        fss -= (n/radius)**2*c*np.cos(n*theta)
        far -= factor*sqrt(2/pi)*np.exp(-1j*pi/4)*dj/dh*np.cos(n*theta)
    h = 0.3 + np.cos(3*theta) - 0.6*np.sin(7*theta)
    hs = (-3*np.sin(3*theta)-4.2*np.cos(7*theta))/radius
    g = hs*fs + h*(fss+f)
    current = (f.conj()*fs).imag
    stress = current - (fs.conj()*fss).imag
    load = (f.conj()*g).imag
    assert abs(np.mean(load)) < 1e-12*max(1, np.max(abs(load)))
    frequencies = np.fft.fftfreq(nodes, 1/nodes)
    coeff = np.fft.fft(load)
    coeff[0] = 0
    coeff[1:] *= radius/(1j*frequencies[1:])
    primitive = np.fft.ifft(coeff).real
    ds = 2*pi*radius/nodes
    P = 2*pi*np.mean(np.sin(theta)**2*abs(far)**2)
    errors = []
    for base in [0, 53, 371]:
        A = primitive - primitive[base]
        C = -ds*np.sum(np.sin(theta)*np.cos(theta) *
                       (A*stress + current*(fs.conj()*g).imag))/P
        assert abs(C-h[base]*current[base]) < 2e-9, (C,base)
        reliable = abs(current)>0.01*max(abs(current))
        err = np.max(abs((A[reliable]+C)/current[reliable]-h[reliable]))
        assert err < 5e-8, (radius, base, err)
        errors.append(err)
    print(f"ka={radius:g}  max height error={max(errors):.3g}  flux={P:.7g}")


if __name__ == "__main__":
    for radius in (0.1, 0.5, 1, 2, 3.8317059702075125, 6.3, 10):
        check(radius)
