"""Freeze one approximate MFS response for each Jacobi--Anger incident mode."""

import ctypes
import ctypes.util
import json
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in (HERE, *HERE.parents) if (p/"soft-cubic-mfs448-trial.json").is_file())
sys.path.insert(0, str(ROOT))
from soft_laurent_return_check import bessel_real


def setup(sources, limit, rows):
    theta = 2*np.pi*np.arange(rows)/rows
    t = np.exp(1j*theta)
    wall = 2*t+.32*np.exp(.22j)/t+.16*np.exp(.85j)/t**2+.045*np.exp(-.41j)/t**3
    args = 16*abs(wall[:, None]-sources)
    phi = .25*(1j*bessel_real("j0",args)-bessel_real("y0",args))
    lib = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))
    jn = getattr(lib, "_jn" if sys.platform == "win32" else "jn")
    jn.argtypes = [ctypes.c_int, ctypes.c_double]
    jn.restype = ctypes.c_double
    rho, phase = 16*abs(wall), wall/abs(wall)
    orders = np.arange(-limit, limit+1)
    js = np.asarray([[jn(m, v) for v in rho] for m in range(limit+1)])
    modal = js[abs(orders)].T*(1j**(abs(orders)%4))*phase[:,None]**orders
    return phi, modal


def main():
    data = json.loads((ROOT/"soft-cubic-mfs448-trial.json").read_text())
    sources = np.array([complex(float.fromhex(x),float.fromhex(y)) for x,y in data["sources"]])
    limit = 112
    phi, modal = setup(sources, limit, 896)
    coeff, _, rank, _ = np.linalg.lstsq(phi, modal, rcond=1.5e-14)
    print("rank, sum of per-mode coefficient l1, largest column l1:",
          rank, abs(coeff).sum(), abs(coeff).sum(axis=0).max(), flush=True)
    test, exact = setup(sources, limit, 2048)
    err = test@coeff-exact
    print("unverified sum of RMS residuals:", np.linalg.norm(err, axis=0).sum()/np.sqrt(len(err)),flush=True)
    np.savez_compressed(HERE/"cubic-incidence-mfs448.npz", sources=sources,
                        modes=np.arange(-limit,limit+1), coefficients=coeff)


if __name__ == "__main__":
    main()
