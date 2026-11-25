"""Locate limiting incident angles using one outgoing angular column per wave."""
import importlib.util
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "audit"
spec = importlib.util.spec_from_file_location("cubic_fields", AUDIT / "cubic-oval-angular-sensitivity.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
bank = np.load(HERE.parent / "radiation" / "cubic-incidence-mfs448.npz")
src, coeff, modes = (bank[key] for key in ("sources", "coefficients", "modes"))


def angular_samples(count, n_theta):
    angles = np.arange(count) * 2 * np.pi / count
    dirs = np.exp(1j * angles)
    unit = np.exp(2j*np.pi*np.arange(n_theta)/n_theta)
    c = coeff @ np.exp(-1j*modes[:,None]*angles)
    wave = 16*np.real(unit[:,None]*np.conj(dirs))
    return angles, dirs, unit, c, wave


def closest_chord(u):
    diff = np.roll(u, -1, axis=0) - u
    t = np.clip(-np.real(u*np.conj(diff)) / np.maximum(abs(diff)**2, 1e-28), 0, 1)
    return np.min(abs(u+t*diff), axis=0)


def main():
    angles, dirs, unit, c, wave = angular_samples(128,1024)
    wall=base.m.frame(len(unit))
    norm=wall/abs(wall)
    best=np.ones(len(angles))
    best_tag=np.zeros(len(angles))
    for j in range(1,11):
        z=(1-j/10)*wall+j/10*2.7*norm
        out=base.near_scatter(z,src,c)
        near=np.exp(16j*np.real(z[:,None]*np.conj(dirs)))-out
        score=closest_chord(near)
        best_tag=np.where(score<best,-j,best_tag); best=np.minimum(best,score)
    anchor=base.near_scatter(2.7*unit,src,c)
    m=np.arange(-120,121)
    b=np.fft.fft(anchor,axis=0)[m%len(unit)]/len(unit)
    rs=np.arange(2.7,112,.15)
    h=base.m.hankels(rs,120)
    h/=h[:1].copy()
    last_above=np.zeros(len(dirs))
    final_row=None
    for r,row in zip(rs,h):
        fr=np.zeros((len(unit),len(angles)),complex)
        fr[m%len(unit)]=b*row[abs(m),None]
        sc=np.fft.ifft(fr,axis=0)*len(unit)
        size=np.max(abs(sc),axis=0)
        last_above=np.where(size>=.98,r,last_above)
        total=np.exp(1j*r*wave)-sc
        safe = np.maximum(closest_chord(total), 1-size)
        best_tag=np.where(safe<best,r,best_tag); best=np.minimum(best,safe)
        final_row=np.sum(abs(fr),axis=0)
    for j in np.argsort(best)[:10]:
        print("old-ring chord",j, angles[j], best[j], best_tag[j],flush=True)
    for j in np.argsort(last_above)[-5:]:
        print("large outgoing cutoff",j,angles[j],last_above[j],flush=True)
    print("largest outgoing l1 final circle",max(final_row),flush=True)
    np.savez(HERE/"cubic-exterior-modal-pilot-results.npz",angles=angles,margin=best,tag=best_tag,last=last_above)


if __name__=="__main__":
    main()
