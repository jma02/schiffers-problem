"""Exploratory conormal sign count for other axes of incidence."""
import importlib.util
from pathlib import Path
import numpy as np

loader = importlib.util.spec_from_file_location(
    "certificate", Path(__file__).with_name("ellipse-flux-check.py"))
certificate = importlib.util.module_from_spec(loader)
loader.loader.exec_module(certificate)


def scan():
    k = 6.851763375
    directions = np.arange(129)*np.pi/256
    direction = np.array([np.cos(directions), np.sin(directions)])
    sx, sy, _ = certificate.init(k)

    def grid(count):
        t = np.arange(count)*2*np.pi/count
        return np.array([np.cos(t), np.sin(t)/2]).T

    walls = grid(192)
    dists = np.hypot(walls[:,0,None]-sx,walls[:,1,None]-sy)
    weights = np.linalg.lstsq(.25j*certificate.initial_hankel(k*dists),
                              -np.exp(1j*k*(walls@direction)), rcond=1e-13)[0]
    walls = grid(256)
    normal = walls*np.array([.5,2])
    dx, dy = walls[:,0,None]-sx, walls[:,1,None]-sy
    dists = np.hypot(dx,dy)
    delta = 1e-6
    deriv = (certificate.initial_hankel(k*dists+delta)
             -certificate.initial_hankel(k*dists-delta))/(2*delta)
    geom = (normal[:,0,None]*dx+normal[:,1,None]*dy)/dists
    q = (1j*k*(normal@direction)*np.exp(1j*k*(walls@direction))
         +.25j*k*(deriv*geom)@weights)
    phases = np.exp(1j*np.pi*np.arange(128)/128)
    counts = []
    for z in q.T:
        phases_seen = []
        for rotated in (z[:,None]*phases).T:
            r = rotated.real
            signs = np.sign(r[abs(r)>.12])
            phases_seen.append(np.sum(signs != np.roll(signs,1)))
        counts.append((min(phases_seen),max(phases_seen)))
    counts = np.asarray(counts)
    print("minimum across all (angle,phase), minimum across angle of best phase",
          np.min(counts,axis=0))
    print("angle degrees and range on first occurrence of each count pair")
    for pair, i in zip(*np.unique(counts,axis=0,return_index=True)):
        print(round(np.degrees(directions[i]),3), pair)


if __name__ == "__main__":
    scan()
