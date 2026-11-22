# The filled union of two equal-data soft obstacles has a Newtonian capacity cost

Fix one traveling plane \(I(x)=e^{ikd\cdot x}\), with \(k>0\), in three dimensions. Consider two sound-soft solids \(D_i\) giving its same full complex far field. Their boundaries are compact \(C^2\) surfaces and their exteriors \(E_i\) are connected. Let \(G\) be the unbounded component of \(E_1\cap E_2\), \(H=\mathbb R^3\setminus G\) the compact filled union, and \(\Omega_i=E_i\setminus\overline G\). The two discrepancy fluids may overlap. If the two walls intersect in zero surface area, then
\[
 \boxed{\quad 2\,\operatorname{cap}(H)
        <\sum_{i=1}^2\int_{\Omega_i} s_i(x)\,dx,\qquad
 s_i=|U_i|\,[k^2-|\nabla\arg U_i|^2]_+ .\quad}                    \tag{1}
\]
Set \(s_i=0\) where \(U_i=0\). Capacity is normalized by \(\operatorname{cap}(B_a)=4\pi a\). The theorem includes strictly nested solids, solids with disjoint boundaries and arbitrary interlocking solids with negligible wall intersection. In particular different connected analytic boundaries have negligible intersection. Neither candidate has a volume, frequency, topology, or symmetry bound. At points of nonzero \(U\), \(\nabla\arg U=\Im(\bar U\nabla U)/|U|^2\). The positive part in (1) measures precisely where the local rate of phase change is smaller than the incoming wavenumber.

## 1. A pointwise test on every point of the filled union

Use \(N(x)=1/(4\pi|x|)\), \(\Phi_k=e^{ik|x|}N\), and \(q_i=\partial_\nu U_i\) with \(\nu\) into the fluid. Extend each physical total field by zero in its own solid, denoting this full-space field by \(W_i\). Directly in distributions,
\[
 W_i(z)=I(z)-\int_{\partial D_i}\Phi_k(z-x)q_i(x)\,dS(x).
\]
The exterior Green representation gives the formula outside and continuity plus the outgoing whole-space representation gives it also inside, including at interior eigenfrequencies. Equivalently, the zero extension has \((\Delta+k^2)W_i=q_i\,dS\) and the free outgoing fundamental solution has \((\Delta+k^2)\Phi_k=-\delta_0\).

Set \(b_i=|U_i|\,1_{\Omega_i}\), extended by zero. It is continuous on all space, because \(U_i\) vanishes on the boundary of its discrepancy region (both fields agree in \(G\)). Where nonzero in \(\Omega_i\),
\[
 -\Delta b_i=b_i(k^2-|\nabla\arg U_i|^2)\le s_i .
\]
The distributions \(\mu_i=\Delta b_i+1_{\Omega_i}s_i\) are positive finite measures. Indeed truncate with \((b_i-\epsilon)_+\), supported compactly in the positive set, and pass to zero in the convex truncation inequality. At a smooth boundary portion where a native soft field reaches zero, \(\mu_i\) has surface density \(|q|\). To allocate the charges, take a ball at a wall point not on the other boundary. If its fluid side is accessible from \(G\), the other candidate's field extends across it with the same conormal and its discrepancy is on the interior side. Otherwise the native fluid side itself is in its own discrepancy. Thus \(\mu_1+\mu_2\) dominates the sum of both native conormal variations off the common boundary set. All these arguments apply even if the boundary of \(G\) is irregular. [Independent wall-allocation and common-source argument](soft-acoustic-amplitude-combs.md)

Since \(b_i\) is compactly supported, \(N*\mu_i=N*(1_{\Omega_i}s_i)-b_i\) as distributions. Both \(N*(1_{\Omega_i}s_i)\) and the potentials of the absolute native surface charges are continuous, so the inequality below holds at every point, including the walls. Write \(P=N*(1_{\Omega_1}s_1+1_{\Omega_2}s_2)\). Positivity, \(|\Phi_k|=N\), and the representation yield
\[
              P(z)\ \ge\ \sum_i\big[b_i(z)+|I(z)-W_i(z)|\big].       \tag{2}
\]
Throughout \(H\), \(b_i=|W_i|\). On \(\partial G\) the common field has zero value by the soft condition on an accessible wall. Hence (2) gives \(P(z)\ge2\) on **all of \(H\)** by the triangle inequality and \(|I|=1\). In \(G\) it gives \(P(z)\ge2|U^s(z)|\), where \(U^s\) is determined by the common measurement.

There can be at most one point of equality in \(P(z)\ge2\) on \(H\). In fact equality requires equality in the complex layer triangle inequality on the entire first wall. Nonvanishing conormal points are dense there by boundary Cauchy uniqueness. Equality at two distinct poles \(z,w\) would force \(\exp(ik(|y-z|-|y-w|))\) constant in \(y\) on an entire connected wall, first on the nonzero set and then by continuity. Consequently the difference of distances itself is constant there. Off the line of the poles, that difference is strictly monotone along any line parallel to \(z-w\); an open bounded solid has a parallel line with two different wall intersections. Apply this to a single closed boundary component. The argument also covers a pole on a wall by continuity away from the pole. Integrating over the equilibrium measure of \(H\), which has no atoms, proves (1): its Newtonian potential is at most one everywhere and its mass is \(\operatorname{cap}(H)\).

**What worked.** Taking the absolute value of the three-dimensional outgoing point-source kernel leaves exactly the positive Newton kernel. Testing all poles recovers a lower bound on every point of the filled union, including any joint fluid pockets. Testing only the origin or only a pole inside the smaller solid need not detect the strongest constraint. **Limit.** An upper bound on \(s_i\) is needed to turn this necessary condition into exclusion. Knowing the far field does not automatically supply a single continuation inside arbitrary material.

## 2. A single prescribed measurement and an enclosing-rival test

Suppose the smaller body \(D\) and its physical field are known or reconstructed, with a strict outer rival \(K\) contained in a known enclosure \(M\). Then \(C=K\setminus\bar D\), \(s=s_D\) there, and the preceding conclusions give
\[
 2\operatorname{cap}(\bar K)<\int_C s,\qquad
 (N*(s1_C))(z)\ge \begin{cases}
 2,& z\in\bar D,\\
 1+|U(z)|+|I(z)-U(z)|,& z\in C .
 \end{cases}                                                        \tag{3}
\]
On the latter set the inequality is strict except possibly at one point by the same two-pole argument. The potential and mass integrals over \(M\setminus\bar D\) give upper bounds uniform over all \(K\) in that enclosure. For a sequence of disjoint nested connected walls \(D_1\Subset\cdots\Subset D_N\), summing (1) gives \(2\sum_{j=2}^N\operatorname{cap}(\bar D_j)<\int_{D_N\setminus\bar D_1}s_1\). Alternatively a pole in \(D_1\) requires potential at least \(2(N-1)\).

There is a spectral test involving the free-space Laplacian and just one known field. Set \(h=1+|U|+|I-U|\), \(V=1_{M\setminus\bar D}s/h\), so \(0\le V\le k^2/2\). A strict outer rival would force a negative direction of the quadratic form
\[
             \int_{\mathbb R^3}|\nabla\psi|^2-\int_{\mathbb R^3}V|\psi|^2 .
\]
Indeed take \(\psi=N*(1_Cs)\) in the homogeneous energy space. The Newton energy identity gives \(\int|\nabla\psi|^2=\int_C s\psi\), whereas \(\int_C s\psi^2/h>\int_C s\psi\) by (3) and the positive mass of \(s\) on the shell. Approximation by compactly supported smooth tests is legitimate for bounded compact potentials. Thus nonnegativity alone suffices to exclude all such rivals. This is a test against arbitrary shape changes in \(M\). Positive spectral cost in the original Dirichlet domain is a different condition.

An alternative uses repeated evaluation of (3). Start with \(A=M\setminus\bar D\). Remove points where \(N*(s1_A)<h\), keep the rest, and recompute. Every genuine shell remains at every step. A single point of \(\bar D\) where the recomputed potential is below two excludes all strict enclosing rivals for this mask. Positive density and monotone convergence justify passing to the limiting mask. A nonempty surviving set by itself does not construct an obstacle.

## 3. Partial wall coincidences and other dimensions

For any common wall set \(S=\partial D_1\cap\partial D_2\) of positive area, drop its contributions in both allocation estimates and set \(L_i(z)=\int_S\Phi_k(z-y)q_i(y)\,dS(y)\). Then (2) holds with \(|I-W_i|\) replaced by \(|I-W_i-L_i|\), giving \(P\ge\sum_i|I-L_i|\) on \(H\). The sharper allocation needs to subtract only the common exterior-accessible source, on which the two conormals agree on ordinary same-sided faces. [Shared-wall proof](soft-acoustic-amplitude-combs.md)

There is also a dimension-independent formulation using a fixed enclosing open ball \(A\) with positive clearance around \(H\). Let \(G_A\) be its positive Laplace Dirichlet Green kernel and \(\Phi_{k,n}\) the free outgoing Helmholtz fundamental solution. Take a finite constant \(c\ge1\) bounding \(|\Phi_{k,n}(z-y)|/G_A(z,y)\) for distinct \(z,y\) in a compact inner ball containing \(H\). Such a bound exists by the usual identical leading diagonal singularities (logarithmic in \(n=2\)) and positivity off the diagonal. The Dirichlet Green potential of \(1_{\Omega_1}s_1+1_{\Omega_2}s_2\) is at least \(2/c\) on \(H\) when wall overlap is negligible. This follows as in (2), with \(b_i\) zero on \(\partial A\). Integrating against the relative equilibrium measure gives \((2/c)\operatorname{cap}_A(H)\le\sum_i\int_{\Omega_i}s_i\). In \(n\ge3\) one can also use the full-space Newtonian kernel and the corresponding bound on \(|\Phi_{k,n}|/N_n\) up to the known diameter. Only in three dimensions is that ratio exactly one at every distance and frequency.

## 4. Checks with a traveling plane and a standing wave

[Reproducible potential checks](soft-newton-slow-phase-check.py). For a physical soft sphere of radius \(a\) at \(k=1\), we integrated the exterior slow-phase density on \(a<r<R\) using spherical partial waves. The mass column is divided by \(2\operatorname{cap}(B_a)\). The three potential values are at axial coordinates \(-0.95a,0,0.95a\). A value below two at **any** of them excludes a strict enclosing rival in the tested ball by (3).

| \(a,R\) | Mass ratio | Upstream potential | Central potential | Downstream potential |
|---|---:|---:|---:|---:|
| 1, 1.5 | 0.027812 | 0.080450 | 0.041309 | 0.029085 |
| 1, 3 | 1.024202 | 1.164021 | 0.874678 | 0.685644 |
| 2, 4 | 1.123549 | 2.057772 | 1.347666 | 0.950800 |
| 4, 6 | 1.478971 | 3.877538 | 2.223180 | 1.421267 |
| 6, 9 | 3.463956 | 8.844994 | 5.329984 | 3.412299 |

The \(a=4,R=6\) example illustrates why multiple pole locations matter. The mass ratio exceeds one and the central test exceeds two, yet the downstream test gives \(1.421267\). For \(a=6,R=9\) all three tested points leave this particular enclosure unresolved. These are quadrature results, not intervals.

For a separate exact sign test use the radial real standing field \(I(r)=\sin r/r\) with two non-scattering soft spheres \(a=\pi,\ R=2\pi\). Its shell density is \(|\sin r|/r\). The resulting Newtonian potential at radius \(p\) is the shell field magnitude, extended by zero off the shell, plus \(a/\max(a,p)+R/\max(R,p)\), by the spherical layer formula. The center gives exactly two; the constant-modulus traveling-wave premise is essential for a lower bound of two on the entire solid. Six numerical evaluations reproduced the exact formula to \(10^{-12}\).

**What worked.** The downstream pole can detect a violation missed by both total mass and the center. **What remains.** High-frequency fields can have enough slow-phase density to pass all of these necessary tests. The inequalities give no reconstruction from an arbitrary surviving mask.


A separate directed-rounding calculation treats the converse configuration, with the **outer** true sphere \(B_6\) and a possible buried competitor containing \(B_2\). At \(k=1\) the entire analytically continued annulus satisfies \(\int_{B_6\setminus B_2}s/(8\pi\cdot6)<0.587\) from 256 radial and 512 polar cells. Any buried rival in this core class would require this ratio to exceed one. The shell width is four and its ordinary Dirichlet spectrum has at least four eigenvalues strictly below one: take the first radial Dirichlet sine divided by \(r\) with degree zero and the three degree-one angular modes. The derivative quotient of each degree-one trial is at most \(\pi^2/16+5/16<1\); indeed its potential correction is \(2\int_2^6 r^{-2}\sin^2(\pi(r-2)/4)dr/\int_2^6\sin^2(\pi(r-2)/4)dr\le(1/4+1/16)\) by reflecting the two halves and bounding \(r^{-2}+(8-r)^{-2}\) there. This illustrates why the phase estimate carries information beyond the simple third-eigenvalue cut. [Outward-rounded calculation](slow-phase-sphere-certificate.py)

## 5. Exact point-source tests in every dimension

In all dimensions set \(M(r)=|\Phi_{k,n}(r)|\) and \(c(r)=\partial_r\arg\Phi_{k,n}(r)\). The exact distributional equality \((\Delta+k^2)M=-\delta_0+M c^2\) replaces the positive harmonic Newton kernel above. The same two-boundary allocation gives, for every \(z\) in the filled union and negligible common-wall area,
\[
 \sum_i\int_{\Omega_i}M(|x-z|)\,[c(|x-z|)^2-|\nabla\arg U_i(x)|^2]_+|U_i(x)|\,dx\ \ge 2 .
\]
This also works in the logarithmic two-dimensional case. For \(n\ge4\), \(c<k\) and \(Mc^2/k^n\) has a finite dimension-only supremum. Every such collision in dimensions four and five therefore satisfies, respectively,
\[
 k^2\sum_i\int_{\Omega_i}s_i>32,\qquad
 k^3\sum_i\int_{\Omega_i}s_i>24\sqrt3\,\pi^2 .
\]
[Hankel proof, endpoint and constants](soft-hankel-pole-all-dimensions.md) · [Independent three-dimensional normalization](soft-pole-outersolid-capacity.md)

In dimension five the elementary formula is \(Mc^2=k^5 t/[8\pi^2(1+t^2)^{3/2}]\), \(t=kr\). The sharp maximum follows from \(4(1+x)^3-27x=(2x-1)^2(x+4)\), \(x=t^2\). The separate normalized radial incident wave \(I(r)=3(\sin r-r\cos r)/r^3\) at \(k=1\) gives a non-scattering exact control between successive roots of \(\sin r-r\cos r=0\). At the center the two boundary contributions equal one each and the phase derivative vanishes in the shell. Four distinct shell pairs give central potential two to twelve displayed decimals. These standing waves test the identity at a pole with unit incident value. [Exact constant and radial check](soft-five-dimensional-pole-check.py)

## 6. When the criterion proves uniqueness from the original measurement

Suppose the measured largest soft solid \(H_0\) is itself an admissible connected candidate. Suppose also that the field is single valued throughout \(H_0\setminus S\), where the compact core \(S\) is known to belong to every candidate, and that this continuation is compatible with their native exteriors. Put \(s=|U|[k^2-|\nabla\arg U|^2]_+\) there. Every distinct smaller competitor has disjoint wall from the wall of \(H_0\) by same-side soft contact propagation; for this assertion use a connected outer wall. Its fluid shell is contained in the measured region. In dimension three any one of the following suffices to conclude that the entire one-wave list consists of \(H_0\): \(\int_{H_0\setminus S}s\le 2\operatorname{cap}(H_0)\), or \(N*(1_{H_0\setminus S}s)<2\) anywhere on \(H_0\). The full angular far field, \(k\) and \(d\) stay fixed. The positive threshold is supplied by the outer candidate even if the rival is allowed to have arbitrarily small capacity. The test needs a continuation or an independently certified upper bound on its integrand. [Largest candidate and containment](soft-largest-reconstruction-discrete-frequencies.md)
