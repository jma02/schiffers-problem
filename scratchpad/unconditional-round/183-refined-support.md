# One-wave planar uniqueness through electrical radius 2.15

Let \(D\) be a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary. At any prescribed wavenumber \(k>0\), if \(D\) fits in a closed disk of radius \(43/(20k)\), its full complex far field for any one prescribed traveling plane wave identifies it among all obstacles in this class. The rival can have any size, position and number of components. This improves the one-sided radius from \(2.13/k\) to \(2.15/k\). [Previous six-sided enclosure](181-radius.md) · [Combined interval and spectral verifier](183-refined-support.py)

The new enclosure has sixteen sides. Its first six sides first bound the possible locations of all further contacts. Each subsequent direction is tested only where the preceding supporting inequalities permit a rival wall. This makes it possible to cut off parts of the polygon which the single-direction calculation allowed. The numerical proof uses the original scalar Fourier coefficient bound at the larger radius.

## The supporting directions, in proof order

Scale to \(k=1\), center the containing disk at zero and choose the incident plane \(e^{ix_1}\). For each row with normal \(v=(v_1,v_2)\), the table certifies \(v\cdot X<b\) for every point of any matching rival. When \(v_2=1\), it also certifies the row with normal \((v_1,-1)\) by reflecting the whole experiment across the incidence axis. The last three columns count the polar boxes in the interval proof of the representative row.

| Step | Normal \(v\) | Edge \(b\) | Last depth | Boxes at last depth | Total boxes |
|---:|---|---:|---:|---:|---:|
| 0 | \((1,0)\) | \(1461/256\) | 8 | 952 | 216,157 |
| 1 | \((-1,0)\) | \(143/32\) | 9 | 5,471 | 876,091 |
| 2 | \((-5/16,1)\) | \(461/128\) | 8 | 800 | 82,295 |
| 3 | \((5/16,1)\) | \(261/64\) | 10 | 159,627 | 746,827 |
| 4 | \((-3/8,1)\) | \(469/128\) | 8 | 0 | 1,530 |
| 5 | \((-1/2,1)\) | \(495/128\) | 7 | 0 | 1,219 |
| 6 | \((3/16,1)\) | \(489/128\) | 8 | 14 | 3,559 |
| 7 | \((3/32,1)\) | \(471/128\) | 7 | 266 | 2,411 |
| 8 | \((-1/4,1)\) | \(227/64\) | 8 | 631 | 5,104 |

**Dependence between rows.** Steps 0, 1 and 2 use no earlier guard. For each \(j=3,\ldots,8\), the test uses exactly the strict inequalities from all steps \(i<j\), including both reflected normals for each oblique row. No step uses its own conclusion. At the last depth of steps 4 and 5 the preceding guards exclude every remaining child box geometrically. All nine steps terminate with zero unresolved boxes. The verifier implements these dependencies in the function `earlier_guards`.

If a rival violates a proposed bound, take a point on it maximizing \(v\cdot X\). Each supporting half-plane checked lies strictly beyond the native disk. The open half-plane beyond the rival's maximizing line is in the unbounded common exterior. The exterior side of a small wall graph meets that half-plane and is connected, so the native analytic total \(U\) agrees with the rival's field there and vanishes along the graph. This argument applies also to a disconnected rival. For \(\tau=(v_2,-v_1)\), a supporting point must satisfy
\[
            U=U_\tau=0,\qquad U_{\tau\tau}=s U_v\quad(s\ge0).
\]
When the gradient is nonzero, a regular real quadrature makes the wall an analytic graph with a maximum in the outward coordinate. Its second derivative gives the sign of \(s\). At a singular zero, second-order expansion on the \(C^1\) tangent graph gives \(U_{\tau\tau}=0\). At a later step the hypothetical maximizing point must also satisfy all the established inequalities, since they constrain the entire rival. [Supporting-point proof](172-walls.md)

## Exterior estimates and the mode count

At \(43/20<j_{0,1}\) the filled-disk energy comparison places the native outgoing coefficients in a weighted Hilbert ball for each positive multiplier used in the certificate. All four readings come from the same coefficient vector. After subtracting the first two readings and recentering the ball, the bend test checks positivity of a real quadratic on the entire nonnegative curvature ray. The two-reading test can settle a box before the curvature calculation is needed. Between radii \(5/2\) and 32 the interval checks examine 1,935,193 boxes in total. All proposed outer half-planes miss \(r\le5/2\). For \(r\ge32\) the rational bound on scattered modulus evaluates to approximately \(0.98249155610093\) and the verifier checks it is below \(9825/10000\). There the unit incident wave cannot be canceled. The strict estimates on closed boxes persist for a native obstacle touching its enclosing disk by dilation and continuity of the exterior solutions and their derivatives. [Jet and far-field verifier](172-jet-cert.py) · [Exact trace weights and angular tails](162-trace.py)

At mesh spacing \(1/8\), stopping at the initial six-sided polygon gives an upper count of three on 4,090 cells, which does not exclude a discrepancy. Let \(P\) be the intersection of the sixteen certified open half-planes. It contains the native disk strictly. The weighted Dirichlet count at square mesh spacing \(1/8\) gives at most two eigenvalues at or below one on 3,938 cut cells. The proof uses exact rational area and first moments where the cells meet the polygon. The resulting weighted nearest-neighbor matrix is checked by integer inertia bounds. The polygon after steps 0 through 7 alone also gives an upper count of two at mesh spacing \(1/16\) on 15,586 cut cells. [Weighted count and variational justification](179-radius.md) · [Cut-cell verifier](178-cut-cells.py)

For distinct equal-data obstacles, a connected bounded discrepancy on at least one native side contains two independent real Dirichlet pressure quadratures at eigenvalue one. Independence follows by continuation to infinity and the prescribed traveling incidence. The ground state on that chamber is simple and lies strictly below one. As the chamber lies in \(P\), zero extension would give three independent trials there of Rayleigh quotient at most one, contradicting the verified count. This proves the claim. [Discrepancy construction](../angular-obstruction.md)

Run from the repository root with Python and NumPy.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/183-refined-support.py
~~~

An optional argument from `0` through `8` runs the corresponding row with the exact guards listed above. The argument `spectrum` reproduces the final polygon count.
