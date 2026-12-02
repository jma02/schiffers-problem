# A single reflected Fourier coefficient and seven asymmetric supporting lines

In the plane, one prescribed traveling wave identifies every admissible sound-soft obstacle contained in a closed disk of radius \(1.985/k\). The competing obstacle can have any size, position or number of components. This certificate uses the native field and its first tangential derivative at supporting contacts. Both the native and rival boundaries may be one-sided \(C^{1,\mathrm{Dini}}\) with connected exterior. [Interval verifier](171-odd-support.py) · [Supporting point and discrepancy proofs](165-wall-support.md)

Scale to \(k=1\), center the containing disk at the origin, and rotate the plane wave to \(p=e^{ix}\), removing its common constant phase. Write the outgoing scattered field outside the disk as
\[
   B_0H_0(r)+\sum_{n\ge1}H_n(r)(B_n^c\cos n\theta+B_n^s\sin n\theta).
\]
A reflection across the incident axis preserves the prescribed wave and reverses every sine coefficient, leaving each cosine coefficient fixed. Thus choose the coordinates once so that \(\Im B_2^s\ge0\). This choice works for the entire experiment. The reference obstacle and its measured field may both be asymmetric.

For a candidate with a supporting contact of normal \(v=(v_x,v_y)\) outside the native disk, put \(\tau=(v_y,-v_x)\). If the exterior supporting half-plane misses the reference disk, the native field must satisfy \(U=\partial_\tau U=0\) there, by agreement in the common unbounded exterior and the tangent to the wall. For complex multipliers \(l,z\), set \(L=\Re(lU+z\partial_\tau U)\). Let \(\beta=\tau\cdot e_r,\eta=\tau\cdot e_\theta\). On the two outgoing coefficients of order \(n\) its complex multipliers are
\[
  E_n^c=R_n\cos n\theta-A_n\sin n\theta,\quad
  E_n^s=R_n\sin n\theta+A_n\cos n\theta,\quad
  R_n=lH_n+z\beta H_n',\quad A_n=z\eta nH_n/r .
\]
Only the cosine coefficient occurs at zero order. Set \(w_0=1,w_n=2\) for positive orders, and \(q_n=J_n(a)/(\lambda J_n(a)-Y_n(a))\), \(T=\sum w_nq_n\). For each admitted multiplier \(\lambda\), the trace inequality is a ball of squared radius \(b=(1+\lambda^2)T/4\) in coefficient coordinates rescaled by \(\sqrt{w_nq_n}\). Its cosine centers are \(-w_nq_n(\lambda+i)i^n/2\) and its sine centers vanish. This change from complex angular exponentials to sine and cosine follows from \(|c_++c_-|^2+|i(c_+-c_-)|^2=2(|c_+|^2+|c_-|^2)\). In particular the chosen sign cuts every such ball exactly through its center. [Energy and coefficient normalization](../quantitative-trace.md)

Let \(M\) be \(L\) evaluated on the centered field, including the incident plane. The exact minimum over a ball with this additional sign restriction is
\[
 M-\sqrt{b}\left[
 \sum_{n\ge0}w_nq_n(|R_n|^2+|A_n|^2)
      -w_2q_2\big(\max(0,-\Im E_2^s)\big)^2
                             \right]^{1/2}.
\]
Indeed \(\Re(E_2^s B_2^s)\) has real coefficient \(-\Im E_2^s\) on \(\Im B_2^s\). If that coefficient is positive, the unconstrained minimizer violates the known sign, and the constrained minimizer has this coordinate zero. If the coefficient is nonpositive the unconstrained minimizer satisfies the sign. The remaining coordinates give their ordinary Hilbert-space norm. A positive lower bound excludes the joint contact. It is important here to retain the real center \(M\) and the sign of this single coefficient at each test point.

At the full radius \(a=397/200\), the seven half-planes excluded by this test are those with \(v_x x+v_y y\ge c\), for the following triples.

| \(v_x\) | \(v_y\) | \(c\) |
|---:|---:|---:|
| \(-3/4\) | \(1\) | \(245/64\) |
| \(-5/8\) | \(-1\) | \(229/64\) |
| \(-3/8\) | \(1\) | \(195/64\) |
| \(-1/4\) | \(-1\) | \(405/128\) |
| \(-3/16\) | \(1\) | \(101/32\) |
| \(15/32\) | \(-1\) | \(645/128\) |
| \(1/2\) | \(1\) | \(317/64\) |

Each excluded half-plane misses the closed radius-\(5/2\) disk. Beyond radius 32 the ordinary scattered-pressure bound is strictly below one. Between these radii the checker uses closed polar boxes and Hankel enclosures through order 16 with rigorous order tails. It selects a real four-dimensional witness at each box midpoint and evaluates its real lower bound on the whole box with outward rounding. Boxes already excluded by the ordinary full-ball bound use that simpler test. The numerical witness can be any real vector. The sign correction uses the lower bound of its nonnegative square, just once at order two. The ordinary variance and center tails use the same bounds as the symmetric-support calculation. For a native obstacle meeting the original test circle, use strict inward dilations and continuous dependence of the direct problem. If the limiting sine coefficient is zero, choose any infinite subsequence with a fixed reflected orientation; zero satisfies either sign. Uniform positive box margins and the uniform far bound pass to the limit. [Hankel and tail verifiers](162-trace.py) · [Polar box geometry](165-wall-support.py)

The rational grid certificate on the intersection of these seven inner half-planes uses cell width \(1/12\). The verifier covers the polygon with 9,700 cells and bounds the number of continuum Dirichlet eigenvalues at or below one by two. Any distinct rival entirely inside that polygon would yield a bounded discrepancy there carrying two independent real Dirichlet eigenfunctions at one, together with its strictly lower ground state. Zero extension contradicts the polygon count. Reflection is an isometry for this spectral test and preserves the comparison with all rivals. [Continuum-to-grid bound and verified inertia](163-grid.py)

As an independent floating-point check, five off-center sound-soft disks supplied 40,000 point, multiplier and linear-functional combinations. Reflection was chosen from the sign of the measured sine coefficient on the radius-three circle. The largest ratio of the observed centered deficit to its predicted half-ball bound was below 0.815. The proof uses the interval verifier.

From the repository root run

```sh
uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/171-odd-support.py
```
