"""Exploratory scan for the first interior charged pressure zero; no interval claims."""
import ctypes
import os
import numpy as np


def bessel_tables(orders, arguments):
    lib = ctypes.CDLL('ucrtbase.dll') if os.name == 'nt' else ctypes.CDLL('libm.so.6')
    tables = []
    for name in ('jn', 'yn'):
        fn = getattr(lib, ('_' if os.name == 'nt' else '') + name)
        fn.argtypes = [ctypes.c_int, ctypes.c_double]
        fn.restype = ctypes.c_double
        tables.append(np.array([[fn(int(n), float(x)) for n in orders] for x in arguments]))
    return tables


def scan():
    step = .125
    radii = np.arange(step, 110.01, step)
    orders = np.arange(90)
    angles = np.linspace(0, np.pi, 377)
    j, y = bessel_tables(orders, radii)
    h = j + 1j*y
    alpha = 2 * (1j ** orders)
    alpha[0] = 1
    plane = np.exp(1j * radii[:, None] * np.cos(angles))
    cosine = np.cos(orders[:, None] * angles[None, :])
    for hard in [True, False]:
        for i in range(1, int(48 / step)):
            a = radii[i]
            modes = np.arange(min(88, int(a)+38))
            jp = orders*j[i]/a-j[i, np.minimum(orders+1, len(orders)-1)]
            hp = orders*h[i]/a-h[i, np.minimum(orders+1, len(orders)-1)]
            ratio = jp/hp if hard else j[i]/h[i]
            c = (-alpha * ratio)[modes]
            first = i if hard else i+1
            last = min(len(radii), i + 260)
            fields = plane[first:last] + ((h[first:last][:, modes] * c) @ cosine[modes])
            unit = fields / abs(fields)
            radial = np.angle(unit[1:]*unit[:-1].conj())
            azimuth = np.angle(unit[:, 1:]*unit[:, :-1].conj())
            wind = radial[:, :-1] + azimuth[1:] - radial[:, 1:] - azimuth[:-1]
            found = np.argwhere(np.abs(wind)>4)
            if len(found):
                if hard:
                    boundary = fields[0]
                else:
                    boundary = (alpha[modes] * (jp[modes] - hp[modes]*ratio[modes])) @ cosine[modes]
                print('hard' if hard else 'soft', 'k', a, 'winding cells', [(float(radii[first+p]), float(angles[q])) for p,q in found[:8]], 'min |wall pressure or radial conormal|', float(abs(boundary).min()), flush=True)
                break
        else:
            print('hard' if hard else 'soft', 'no winding up to 48 on exploratory grid', flush=True)


if __name__ == '__main__':
    scan()
