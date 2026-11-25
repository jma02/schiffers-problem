# Forward current from radius 2.25 to 2.7

The target here is the undeformed sound-soft cubic at $k=16$, in the forward half plane and at radii $2.25\le r\le2.7$ with $r-r_D(\arg x)\ge .008$. The [outer annulus](cubic-outer-forward-current.md) has a smaller transverse aperture above radius 2.7. Below 2.7 the whole forward half plane is tested.

## Experiment 1. Native polar coordinates

The trial used native source evaluations on equally spaced polar radius, absolute azimuth and incidence angle, followed by a local tensor Bernstein enclosure of $q=(J_d+0.1E)/16-.01(|U|^2+|\nabla U|^2/256)$. At radius 2.48 the front-protruding wall is close to the observation sites. On the patch with lab azimuth between 0 and .131 radians the smallest lower bound before the global transfer payment was approximately $4.3\cdot10^{-11}$. The nominal $1.9\cdot10^{-8}$ global arithmetic allowance overwhelmed it. Across the 20 radial intervals from 2.48 to 2.53, 7,061 of 1,261,778 boxes remained unresolved. The same calculation on the patch with lab azimuth between $\pi$ and $\pi+.131$ gave a net lower bound greater than $3.64\cdot10^{-7}$ across 1,314,140 boxes. The native pilot uses coarse uniform scalar error budgets. [Polar experiment](cubic_near_current.py)

**What worked.** The native source method permits radial testing inside the outermost global Hankel anchor. **What failed.** An absolute error allowance wastes the information at points where both physical quadratures and their spatial derivatives are very small. The unfavorable patch does not supply evidence for a negative current.

## Experiment 2. Native Cartesian cells and local mass transfer

The [Cartesian checker](cubic-near-ghost-energy-certificate.py) uses Cartesian and incident-angle Chebyshev interpolation of the three-vector $(4U,\partial_dU/4,\partial_{d^\perp}U/4)$. It computes interval lower bounds on the augmented current and upper bounds on the mass from the corresponding local polynomial. This pays the transfer error in proportion to the local vector norm. The argument, including the wall-distance and clearance estimates, is recorded in the [native certificate](cubic-detached-ghost-energy.md). The near-annulus command uses `--rmin 2.25 --rmax 2.7 --scalar --rows A B`, where both row endpoints are inclusive. The plane-wave pure derivative uses radius bound 2.80 for these rows, including the interpolation squares that extend beyond the observable annulus.

Ten completed Cartesian rows passed, namely 0–1, 27–28, 54–57 and 81–82. Their weakest lower bound on the physical augmented current is $1.4095\cdot10^{-12}$, in row 57. Row 54 includes the narrow region of the positive real axis. The four range logs list individual certified rows. [Rows 0–1](cubic-near-cartesian-0-26.txt) · [Rows 27–28](cubic-near-cartesian-27-53.txt) · [Rows 54–57](cubic-near-cartesian-54-80.txt) · [Rows 81–82](cubic-near-cartesian-81-107.txt)

**What worked.** The local mass estimate resolves the tiny shadow amplitudes that defeated the uniform scalar budget. **What remains untested.** Computation stopped after the separate guard-loop proof identified this cubic for every incidence. This experiment makes a current-positivity claim only for the listed rows. The outer band from 2.7 through 6.5 was completed independently.
