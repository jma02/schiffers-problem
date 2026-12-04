"""Diagnostic finite differences on enlarged/eroded masks. Not eigenvalue enclosures."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import sys
import numpy as np

a = 3.8317059702 / 7.0155866698
for N in ([int(v) for v in sys.argv[1:]] or [28, 36]):
    h = 2 / N
    x = -1 + (np.arange(N) + .5) * h
    xx, yy = np.meshgrid(x, x)
    r = np.hypot(xx, yy)
    for name, remove in [('inner-half', (r <= a) & (yy > 0)),
                         ('outer-half', (r >= a) & (yy > 0))]:
        mask = (r < 1) & ~remove
        q = mask.sum()
        ids = np.full(mask.shape, -1)
        ids[mask] = np.arange(q)
        mat = 4 * np.eye(q)
        for src, dst in [(ids[:-1, :], ids[1:, :]), (ids[:, :-1], ids[:, 1:])]:
            both = (src >= 0) & (dst >= 0)
            v, w = src[both], dst[both]
            mat[v, w] = mat[w, v] = -1
        eig = np.linalg.eigvalsh(mat)[:10] / h**2
        print(N, name, np.round(eig, 3), flush=True)
