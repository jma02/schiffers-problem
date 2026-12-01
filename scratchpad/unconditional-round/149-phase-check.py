"""Check the two-port pressure inequality on perforated planar caps."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


K = 1.3
CENTERS = ((0.65, 0.53), (1.35, 0.53))
RADIUS = 0.23


def boundary_readings(n, holes):
    h = 1 / n
    y, x = np.mgrid[0:n + 1, 0:2*n + 1] * h
    inside = (x > 0) & (x < 2) & (y > 0) & (y < 1)
    for cx, cy in holes:
        inside &= (x - cx)**2 + (y - cy)**2 > RADIUS**2
    row_ids = np.full(x.shape, -1, dtype=int)
    iy, ix = np.nonzero(inside)
    row_ids[iy, ix] = np.arange(len(ix))
    rows, cols = [row_ids[iy, ix]], [row_ids[iy, ix]]
    weights = [np.full(len(ix), 4 - (K*h)**2)]
    trace = np.sin(np.pi*x[-1]/2) * np.exp(1j*K*(x[-1] - 1))
    rhs = np.zeros(len(ix), dtype=complex)
    top = iy == n - 1
    rhs[top] = trace[ix[top]]
    for dy, dx in ((-1, 0), (1, 0), (0, -1), (0, 1)):
        neighbors = row_ids[iy + dy, ix + dx]
        valid = neighbors >= 0
        rows.append(row_ids[iy[valid], ix[valid]])
        cols.append(neighbors[valid])
        weights.append(-np.ones(valid.sum()))
    matrix = coo_matrix((np.concatenate(weights),
                         (np.concatenate(rows), np.concatenate(cols)))).tocsc()
    values = np.zeros(x.shape, dtype=complex)
    values[iy, ix] = spsolve(matrix, rhs)
    values[-1] = trace
    return x[0], values[1] / h


def area(a, b):
    return (a.conjugate()*b).imag


def evaluate(n):
    choices = {'empty': (), 'left': CENTERS[:1], 'right': CENTERS[1:],
               'both': CENTERS}
    solutions = {}
    for name, holes in choices.items():
        x, q = boundary_readings(n, holes)
        solutions[name] = q
        assert np.all(q.real[1:-1] > 0)
        assert np.all(area(q[1:-2], q[2:-1]) > 0)
    i = round(n*0.975)
    j = len(x) - 1 - i
    determinants = {name: area(q[i], q[j]) for name, q in solutions.items()}
    mixed = area(solutions['left'][i], solutions['right'][j])
    assert 0 < determinants['both'] < determinants['left'] < determinants['empty']
    assert np.isclose(determinants['left'], determinants['right']) and mixed < 0
    print(f'n={n:3d}, ports {x[i]:.4f}, {x[j]:.4f}, empty={determinants["empty"]:.7f}, '
          f'left={determinants["left"]:.7f}, both={determinants["both"]:.7f}, mixed={mixed:.7f}')
    return x, solutions, i, j


def plot(x, solutions, i, j):
    fig, (cap, phase) = plt.subplots(1, 2, figsize=(8.5, 3.1),
                                    gridspec_kw={'width_ratios': (0.9, 1.3)}, layout='constrained')
    colors = {'empty': '#535D61', 'left': '#087F74', 'right': '#8B4D95'}
    cap.plot([0, 2, 2, 0, 0], [0, 0, 1, 1, 0], color='#535D61', lw=1.8)
    cap.plot([0, 2], [1, 1], color='#BA6723', lw=3)
    for (cx, cy), name in zip(CENTERS, ('left', 'right')):
        cap.add_patch(plt.Circle((cx, cy), RADIUS, lw=1.5, edgecolor=colors[name],
                                 facecolor=colors[name], alpha=0.45))
    cap.scatter(x[[i, j]], [0, 0], c=[colors['left'], colors['right']], s=30, zorder=3)
    cap.text(1, 1.13, 'prescribed pressure on the cut', ha='center', size=9)
    cap.text(1, -0.18, 'two wall positions', ha='center', size=9)
    cap.set(xlim=(-.12, 2.12), ylim=(-.35, 1.34), aspect='equal', title='Possible positions of a hole')
    cap.axis('off')
    zoom = (x > .7) & (x < 1.3)
    for name, color in colors.items():
        angles = np.rad2deg(np.angle(solutions[name]))
        phase.plot(x[zoom], angles[zoom], label='empty cap' if name == 'empty' else name+' hole', color=color)
    values = [np.rad2deg(np.angle(solutions['left'][i])), np.rad2deg(np.angle(solutions['right'][j]))]
    phase.plot(x[[i, j]], values, 'k:', zorder=3)
    phase.scatter(x[[i, j]], values, c=[colors['left'], colors['right']], edgecolor='k', zorder=4)
    phase.set(xlabel='position along the wall', ylabel='phase of inward derivative (degrees)',
              title='Two readings in the wrong order')
    phase.legend(fontsize=8, frameon=False)
    fig.savefig(Path(__file__).with_suffix('.pdf'), bbox_inches='tight')


if __name__ == '__main__':
    for resolution in (40, 80, 120):
        result = evaluate(resolution)
    plot(*result)
