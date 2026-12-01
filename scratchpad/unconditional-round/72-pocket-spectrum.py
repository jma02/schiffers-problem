"""Test the geometric pocket spectrum on two equal bays with closing mouths."""

from pathlib import Path

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import eigsh


def dirichlet_levels(region, spacing, count):
    """Five-point Dirichlet stencil, extending by zero off the grid region."""
    indices = np.full(region.shape, -1, dtype=int)
    indices[region] = np.arange(region.sum())
    edge_rows, edge_cols = [], []
    for left, right in ((indices[:-1], indices[1:]), (indices[:, :-1], indices[:, 1:])):
        occupied = (left >= 0) & (right >= 0)
        edge_rows.extend((left[occupied], right[occupied]))
        edge_cols.extend((right[occupied], left[occupied]))
    rows, cols = np.concatenate(edge_rows), np.concatenate(edge_cols)
    size = region.sum()
    adjacency = sparse.coo_matrix((np.ones(rows.size), (rows, cols)), shape=(size, size))
    laplace = (4 * sparse.eye(size) - adjacency).tocsc() / spacing**2
    initial = np.random.default_rng(721).normal(size=size)
    levels = eigsh(laplace, k=count, sigma=0, which="LM", v0=initial,
                   return_eigenvectors=False, tol=1e-10)
    return np.sort(levels)


def bay_geometry(resolution):
    spacing = 1 / resolution
    mouth = np.sqrt(spacing) / 3
    radius = 2.25 * mouth
    x = (np.arange(-3 * resolution, 3 * resolution) + 0.5) * spacing
    y = (np.arange(-2 * resolution, 2 * resolution) + 0.5)[:, None] * spacing
    width = np.sqrt(np.maximum(1 + y, 0)) * (y**2 + mouth)
    bay = (y > -1) & (np.abs(np.abs(x) - 1) < width)
    solid = (np.abs(x) < 2.6) & (y > -1.25) & (y < 0.7) & ~bay
    distance = spacing * ndimage.distance_transform_edt(~solid)
    enlarged = distance <= radius
    filled = ndimage.binary_fill_holes(enlarged)
    rooms, components = ndimage.label(filled & ~enlarged)
    assert components == 2 and np.all(np.bincount(rooms.ravel())[1:] > resolution**2 / 10)
    return spacing, mouth, radius, x, y, solid, enlarged, filled


def pocket_test(resolution):
    spacing, mouth, radius, x, y, solid, _, filled = bay_geometry(resolution)
    test_region = filled & ~solid
    eroded = spacing * ndimage.distance_transform_edt(filled) > radius
    assert np.all(eroded[solid])
    added_after_erosion = (eroded & ~solid).sum() * spacing**2
    levels = dirichlet_levels(test_region, spacing, 3)

    # Independent Dirichlet calculation on just one limiting bay.
    reference = (y > -1) & (y < 0) & (np.abs(x - 1) < np.sqrt(np.maximum(1 + y, 0)) * y**2)
    target = dirichlet_levels(reference, spacing, 2)
    print(f"{resolution:3d}  {mouth:.4f}  {radius:.4f}  {test_region.sum()*spacing**2:.5f}"
          f"  {added_after_erosion:.5f}"
          f"  {levels[0]:8.3f}  {levels[1]:8.3f}  {levels[2]:8.3f}"
          f"  {target[0]:8.3f}  {target[1]:8.3f}")
    assert abs(levels[1] - levels[0]) < 1e-6 * levels[0]
    return np.abs(levels[[0, 2]] / target - 1), test_region.sum() * spacing**2


def draw_pockets():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    _, _, _, _, _, solid, enlarged, filled = bay_geometry(160)
    colors = ["white", "#c9e3e7", "#5095a0", "#3a444a"]
    regions = np.where(solid, 3, np.where(enlarged, 1, np.where(filled, 2, 0)))
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 2.65),
                             gridspec_kw={"width_ratios": [1.6, 1]})
    for ax, mask in zip(axes, (3 * solid, regions)):
        ax.imshow(mask, origin="lower", extent=(-3, 3, -2, 2), interpolation="nearest",
                  cmap=ListedColormap(colors), vmin=0, vmax=3)
        ax.set_aspect("equal")
        ax.set_axis_off()
    axes[0].set(xlim=(-2.77, 2.77), ylim=(-1.45, 1.16), title="Two open fluid bays")
    axes[1].set(xlim=(0.03, 1.97), ylim=(-1.17, 0.94), title="One bay after dilation")
    axes[0].annotate("Open mouth", xy=(1, 0), xytext=(0, 0.88), ha="center",
                     color="#803e23", fontsize=9,
                     arrowprops={"arrowstyle": "->", "color": "#ab582e", "lw": 1.2})
    items = [Patch(facecolor=colors[i], label=name) for i, name in
             [(3, "Trial solid"), (1, "Added collar"), (2, "Trapped fluid")]]
    fig.legend(handles=items, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.subplots_adjust(top=0.88, left=0.012, right=0.99, bottom=0.17, wspace=0.09)
    fig.savefig(Path(__file__).with_suffix(".pdf"), dpi=210,
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    print("1/dx  mouth   radius   area     eroded       eig1      eig2      eig3    bay λ1    bay λ2")
    results = [pocket_test(n) for n in (80, 160, 240)]
    errors, areas = zip(*results)
    assert np.all(np.diff(errors, axis=0) < 0)
    assert np.all(np.diff(areas) < 0) and areas[-1] > 2 * 32 / 105
    draw_pockets()
