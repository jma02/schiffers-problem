"""Find dual bounds for the equilibrium phase residual using axial test potentials."""

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import math
import sys
import numpy as np


def solve(A, objective):
    rows, count = A.shape
    basis = np.r_[0, np.arange(count - rows + 1, count)]
    for iteration in range(1000):
        B = A[:, basis]
        dual = np.linalg.solve(B.T, objective[basis])
        reduced = objective - dual @ A
        enter = reduced.argmax()
        if reduced[enter] <= 2e-9:
            return dual, basis, np.linalg.solve(B, np.ones(rows))
        per = np.linalg.solve(B, A[:, enter])
        weights = np.maximum(0, np.linalg.solve(B, np.ones(rows)))
        ratios = np.full(rows, np.inf)
        can_leave = per > 1e-10
        ratios[can_leave] = weights[can_leave] / per[can_leave]
        leave = ratios.argmin()
        basis[leave] = enter
    raise ValueError("Simplex did not finish")


def optimize(kappa, alpha, steps, ns=200, nv=125, certificates=False):
    moment = 2 * kappa
    # Use S=X/(2kappa) and V=R-S; reducing X modulo 2pi preserves the bounds.
    S = np.linspace(0, 6.29 / moment, ns + 1)
    V = np.r_[0, np.geomspace(.0001, 40, nv)]
    s, v = np.meshgrid(S, V, indexing="ij")
    s, v = s.ravel(), v.ravel()
    r = s + v
    tests = np.array([.5, .85, 1, 1.15, 1.5, 2.5, 3.5, 4.5, 5, 5.5, 7, 9])
    columns = [np.ones(r.size), r]
    for b in tests:
        columns.append(r / np.sqrt(np.maximum((r - b)**2 + 4*b*v, 1e-14)))
    A = np.array(columns)
    rows = A.shape[0]
    A = np.column_stack((A, np.eye(rows)[:, 1:]))
    phase = np.r_[np.exp(1j*moment*s), np.zeros(rows-1)]
    wall = []
    if certificates:
        import json
        residual = 1-alpha*phase
        residual[-rows+1:] = 0
        table = []
        for j in range(steps):
            direction = np.exp(-2j*np.pi*j/steps)
            dual, basis, weights = solve(A, (direction*residual).real)
            table.append([max(0, round(value * 10**8)) for value in dual[1:]])
        with open("shifted-equilibrium-duals.json","w") as output:
            json.dump(table, output, separators=(",",":"))
        return "Stored dual multipliers, scaled by 10^8"
    for j in range(steps):
        direction = np.exp(-2j*np.pi*j/steps)
        dual, basis, weights = solve(A, (direction*phase).real)
        wall.append(phase[basis] @ weights)
    q = np.cbrt(2)*np.pi
    screen = .934
    inv = 1/screen**2
    t = kappa/q
    L = t * (1+inv*(1-np.exp(-screen*q))) / (1-(2+inv)*(1-np.exp(-screen*kappa)))
    wall = np.array(wall)
    def objective(z):
        return t*abs(z)+L*np.max(np.abs(1-z*wall))
    for step in [.02,.004,.0008,.00016,.000032,.0000064]:
        for loop in range(150):
            options = [alpha+x*step+1j*y*step for x in range(-2,3) for y in range(-2,3)]
            nxt = min(options, key=objective)
            if nxt==alpha:
                break
            alpha=nxt
    return alpha, objective(alpha), np.max(np.abs(1-alpha*wall))


if __name__ == "__main__":
    k = float(sys.argv[1]) if len(sys.argv)>1 else .365
    alpha = complex(float(sys.argv[2]),float(sys.argv[3])) if len(sys.argv)>3 else 1.0428-.2938j
    steps = int(sys.argv[4]) if len(sys.argv)>4 else 64
    print(optimize(k, alpha, steps, certificates="--write-duals" in sys.argv))
