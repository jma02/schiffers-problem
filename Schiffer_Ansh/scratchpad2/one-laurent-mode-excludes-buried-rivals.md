# A shallow conformal critical point and one Laurent-mode perturbation of any planar Jordan host

There is a directly testable obstruction to a matching buried sound-soft rival at a prescribed traveling wave. Suppose the true host's exterior conformal map has a critical point on a continued inward radius. If the native lifted value and its radial derivative are nonzero there and the radius remains nonzero after leaving the wall, it excludes **every** strictly buried rival. Only the native exterior field on the corresponding outward real radial segment and the conformal map are needed for the quantitative sufficient test below.

One consequence is an explicit sequence for every bounded \(C^2\) Jordan host \(D_0\). For its normalized exterior conformal map \(f_0\), put
\[
 g_N(w)=f_0(e^{2/\sqrt N}w),\qquad
 f_N(w)=g_N(w)+\frac{e^{-\sqrt N}}{N}w^{-N}.                    \tag{1}
\]
For all sufficiently large \(N\), these are normalized exterior maps of analytic Jordan hosts \(D_N\), and \(D_N\to D_0\) in wall \(C^1\). For a smooth base the convergence is in every fixed \(C^m\). For every finite \(k_+>0\), **all sufficiently large \(N\) exclude every proper contained admissible rival at each \(0<k\le k_+\), in every individual incident direction.** The rivals may be disconnected and may depend on \(N,k,d\). If the reference exterior nonzero sets are connected on the specified band, the corresponding \(D_N\) are identified against arbitrary rivals there by exterior chamber stability. The perturbation formula itself does not depend on \(k_+\) or \(d\). For an analytic base \(g_N\) can also be replaced by the unchanged \(f_0\) in (1).

For the **same** sufficiently large \(N\), fixing any one frequency leaves only finitely many possibly nonidentifying directions against arbitrary rivals. Fixing any one direction leaves only finitely many possibly nonidentifying frequencies in the whole interval \(0<k\le k_+\). For a finite list of prescribed wave parameters, every sufficiently small nonzero rotation of this \(D_N\) makes every one of those separate waves identifying. Section 4 gives the quantifiers and proof.

Earlier work uses a single high Laurent harmonic on finite Laurent base charts and a physical second wall contact. The present formula starts from the specified exterior map of any \(C^2\) Jordan host. It uses a near-wall derivative contradiction and gives a one-ray certificate applicable also to an unmodified conformal map. [Earlier Laurent construction](../scratchpad/soft-analytic-approximants-all-rivals.md) · [Other analytic-host experiments](analytic-host-buried-competitors.md) · [One-sector hyperbolic continuation](half-rim-reachable-area.md)

## 1. One native outward ray certifies the interior derivative

Let \(r=|w|\), let \(V(t,\theta)\) be the actual physical total after composition with the exterior chart, at exterior log radius \(t=\log r\ge0\). Fix a real angle \(\theta\) and radius depth \(T>0\). The map must extend holomorphically on a slightly larger open sector about this ray down to radius \(e^{-T}\). Quantities on the compact ray below can equivalently be tested with a slightly larger controlled depth. Let \(h=-V_t(0,\theta)\) be the inward log-radial derivative. For brevity denote by \(M\) an upper bound for the absolute values of the transformed Helmholtz potentials in both translation triangles over this ray. The exterior coefficient is
\[
 Q(t,\theta+iy)=k^2e^{2t} f'(e^{t+i\theta-y})(f^\#)'(e^{t-i\theta+y}),
 \qquad t+|y|\le T,\qquad f^\#(w)=\overline{f(\bar w)}.
\]
The inward coefficient is the same formula at \(t=-x,\ x+|y|\le T\). Thus only radii \(e^{-T}\le r\le e^T\) at the same real angle are needed for a modulus bound. Put
\[
 \begin{split}
 A&=\sup_{0\le t\le T}|V_t(t,\theta)|+\sup_{0\le t\le T}|V_\theta(t,\theta)|,\\
 B&=\sup_{0\le t\le T}|V_t(t,\theta)-V_t(0,\theta)|
                         +\sup_{0\le t\le T}|V_\theta(t,\theta)|,\\
 C&=\cosh(T\sqrt M),\qquad E=B+2AMT^2 C .
 \end{split}
\]
It suffices to verify
\[
             E + MT^2 C\,(|h|+E)<|h|.                            \tag{2}
\]
These values include a real tangential derivative on the physical outward ray. If desired \(B\) is bounded by \(T(\sup |V_{tt}|+\sup |V_{t\theta}|)\) there using \(V_\theta(0,\theta)=0\).

For verification, form the odd half-line wave \(W\) in exterior radius \(t\) and imaginary angular time \(y\), with initial data \(V,iV_\theta\) and zero value at \(t=0\), as in the [translation proof](half-rim-reachable-area.md). The free evolution has modulus at most \(2AT\), and the absolute Volterra series gives \(\sup|W|\le 2AT C\). Its \(t\)-derivative on the wall for \(y>0\) is \(V_t(y,\theta)+iV_\theta(y,\theta)\) plus one source integral of length \(y\). Reverse time for \(y<0\). Its negative is the genuinely continued inward conormal \(h(\theta+iy)\), by the Cauchy–Riemann defect equation. Hence \(|h(\theta+iy)-h|\le E\).

The inward solution \(Z(x,\theta)\) has zero initial value and derivative \(h(\theta)\). Its imaginary-angle d'Alembert formula gives \(\sup |Z|\le T(|h|+E)C\) in the inward triangle. Differentiating the free integral with respect to \(x\) takes the mean of the two translated \(h\)'s, and differentiating the Volterra integral takes two boundary terms integrated over \(0\le s\le x\). Consequently
\[
 \sup_{0\le x\le T}|Z_x(x,\theta)-h|
                        \le E+MT^2 C(|h|+E).
\]
Integration gives the same bound for \(|Z(x,\theta)/x-h|\) at \(x>0\). Under (2) the radial derivative stays in a fixed open half-plane through the origin; the value is nonzero everywhere on \(0<x\le T\).

Suppose \(f'(e^{-x_c+i\theta})=0\) at a depth \(0<x_c\le T\), taking the first one if needed. A strictly buried equal-data rival \(K\) would agree with the lifted field in a starting collar. A first material hit before or at \(x_c\) contradicts the nonzero value by continuity. A first return to the true wall would also contradict its physical zero trace there. The limiting physical point at \(x_c\) is therefore in the open rival fluid. The analytic composition \(U_K(f(w))\) agrees with the native lift near this critical parameter by continuation from its regular preceding neighborhoods. It has zero radial derivative at the critical parameter by the chain rule, contradicting (2). This conclusion needs no information about the locations of the rival's walls. An arbitrary-order critical point suffices.

## 2. Placement of critical points in a narrowing collar

For \(C^2\) base walls the exterior map and its nonzero first derivative extend continuously to the closed rim by conformal boundary regularity. In (1) the base maps are holomorphic down to \(|w|>e^{-2/\sqrt N}\). On a rim collar with \(|\log |w||\le N^{-1/2}+C_0/N\), one has bounds \(0<c\le |g_N'|\le C\) for all large \(N\). On balls of radius \(O(1/N)\) at depth \(N^{-1/2}\), Cauchy's estimate on disks of radius a fixed multiple of \(N^{-1/2}\) gives \(|g_N''|=O(\sqrt N)\).

To obtain a critical point near every desired angle, take the nearest of \(\alpha=2\pi j/(N+1)\) and use the logarithmic chart centered at \(L_0=-\sqrt N/(N+1)+i\alpha\). In a disk \(|L-L_0|\le C_0/N\) choose a holomorphic logarithm of \(g_N'(e^L)\), taking its initial argument in \([-\pi,\pi]\). Its value at the center is uniformly bounded and its variation is \(O(C_0/\sqrt N)\). The map
\[
                   L\longmapsto L_0-\frac{\log g'_N(e^L)}{N+1}
\]
preserves this closed disk for sufficiently large fixed \(C_0\), and is a contraction for large \(N\) since its derivative is \(O(1/\sqrt N)\). Its fixed point gives \(g_N'(w)w^{N+1}=e^{-\sqrt N}\), hence \(f_N'(w)=0\). In particular, for each target angle a critical angle is within \(O(1/N)\) and the critical depth is \(N^{-1/2}+O(1/N)\). This argument needs only one nearest grid point for each target; no counting of distinct fixed points is required.

At all radii in the translating triangles to any such critical depth, \(|g_N'|\) is bounded and the ripple derivative has modulus at most \(e^{-\sqrt N}e^{(N+1)(N^{-1/2}+C_0/N)}=O(1)\). Thus \(M=O(1)\) on bounded frequency intervals, even though the continued derivative of the full map actually reaches zero. On the real unit wall all fixed-order derivatives of the added ripple tend to zero. The wall parametrizations converge in \(C^1\) to the fixed regular embedded wall, and in \(C^\infty\) when the base is smooth. They are regular embeddings for all large \(N\). The maps give their physical conformal exteriors: the argument principle on the exterior with the simple pole at infinity counts one preimage, with multiplicity, outside the Jordan curve and none inside. This uses the positive orientation of the perturbed boundary inherited from the base.

## 3. The physical conormal on these real exterior rays

Take a proposed contradicting sequence with \(k_N\to k>0,\ d_N\to d\), after passing to subsequences. The zero-extended physical fields have bounded \(H^1\) norm on a fixed reporting disk and converge locally smoothly in the base exterior by \(C^1\) shape convergence, or the planar filled-Hausdorff convergence proof. After composition with the true exterior maps on a fixed small real strip \(0\le t\le t_0\), their \(H^1\) norms are bounded. On that real strip the map derivatives are uniformly bounded and bounded away from zero. In physical conformal coordinates the fields solve \(\Delta V_N=-Q_N V_N\) in the two real log coordinates, with \(Q_N\) uniformly bounded and zero data at the flat wall \(t=0\).

In two dimensions \(H^1\) on the strip controls every fixed finite \(L^p\) norm. Local Poisson \(W^{2,p}\) estimates up to the homogeneous flat wall thus give uniform \(C^{1,\alpha}\) bounds on smaller strips, taking \(p>2\). One may reflect the field oddly and the bounded potential evenly to apply interior estimates. The real gradients converge to the base physical gradients by compactness and identification in \(t>0\). No bounds on complex angular derivatives of the oscillatory coefficients enter this step.

Select a base angle where the complex outer normal derivative of the limiting total is nonzero; boundary Cauchy uniqueness supplies one. Select a critical parameter as in §2 converging to that angle. There \(|h|\) is bounded below, \(A=O(1)\), and \(B=o(1)\) by the uniform gradient modulus in the shrinking real strip and the zero wall tangential derivative. Taking \(T\) equal to the critical depth (or slightly larger with the same estimates), \(MT^2\to0\). Inequality (2) therefore holds for every sufficiently large index along the sequence, a contradiction. Planar same-side contact deals with a proper contained competitor touching the true wall. To include \(k_N\to0\), all hosts lie in a fixed ball, so rescaling to wavenumber one gives vanishing-capacity containing balls and the [low-frequency exclusion](../scratchpad/capacity-all-dimensions.md).

If every limiting exterior nonzero set is connected, any equal-data competitor must be contained in \(D_N\) for all large indices by [exterior chamber stability](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/mosco-stability-of-nonzero-chambers.md). The argument also gives \(C^2\)-density about \(C^2\) bases without asserting \(C^2\) convergence in (1) for every such map. First approximate the base \(C^2\) wall by smooth embedded walls in \(C^2\), then apply (1) and the smooth convergence for each.

## 4. Arbitrary rivals at the explicit shapes

Fix \(k_+\), then one sufficiently large \(N\) as above. Every possible different matching rival for this particular \(D_N\) must protrude outside it. At each fixed \(k\in(0,k_+]\) the planar exterior angular theorem allows this at only finitely many directions. At each fixed \(d\) the exterior frequency theorem allows it at only finitely many \(k\) in each compact positive subband. The uniform low-frequency ball exclusion already proved in §3 removes a whole interval adjoining zero, so the exceptional set for fixed \(d\) is finite even on \((0,k_+]\). These are deterministic statements about individually measured waves. A direction can be chosen independently of any bound on the number or shape of rival components. The assertions do not supply a numerical bound on either count. [Exterior direction theorem](../scratchpad/soft-angular-exceptional-rivals.md) · [Exterior frequency theorem](../scratchpad/fixed-obstacle-discrete-wall-frequencies.md)

Given a finite list \((k_i,d_i)\) in this band, the rotation angles \(\beta\bmod 2\pi\) for which \(R_\beta D_N\) can fail for at least one listed wave form a finite set. Indeed the unrotated host would fail at \((k_i,R_{-\beta}d_i)\), by rotating the rival and all receiver coordinates as well. Thus **every sufficiently small nonzero rotation** makes each listed single-wave experiment identify the rotated \(D_N\). One finite set of forbidden rotations suffices for a finite collection of the new hosts as well. For a countable list of hosts and prescribed waves the same union argument leaves at most countably many forbidden angles, so arbitrarily small acceptable rotations exist. The critical-point result and finiteness statements concern the explicitly perturbed hosts. For the original \(D_0\), the individual test in §1 requires verification using its own map and field.

**What worked.** The complex potential depends on the size of the map derivative, not its inverse. It stays bounded all the way to a deliberately placed zero of the derivative. Meanwhile the physical radial derivative remains close to its nonzero real wall value over this shrinking distance. A locally regular rival field would force that derivative to vanish.

**Where it stops.** For a given unmodified wall, the individual test requires an actual conformal critical parameter and the inequality (2), or direct verification of the nonzero lifted values and derivative. For the perturbed wall, a prescribed angular and frequency pair can still lie in both finite exceptional fibers when the exterior condition is unavailable.
