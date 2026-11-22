# Independent checks and a physical control for two aperture sources

The [two-aperture theorem](soft-two-aperture-spherical-shells.md) concerns a single traveling wave, all soft rivals, and a ball whose sealed Dirichlet spectrum avoids the prescribed \(k^2\). The true configurations are sufficiently thin admissible solid thickenings of the spherical screen after two small caps have been removed.

## Experiment 1. Transmission, polarity and arbitrary changing rooms

Write \(s=n-1\ge2\) for boundary dimension. The static difference of the two sphere Dirichlet-to-Neumann operators has symbols \((2\ell+n-2)/a\), so is positive and its form norm is equivalent to \(H^{1/2}\). Both fixed-\(k\) spherical symbols differ from their static values by \(O(1/\ell)\) for large \(\ell\), and are regular at the remaining degrees by nonresonance and exterior uniqueness. On the union of two radius-\(\epsilon\) caps,
\[
  \|v\|_2\le C\epsilon^{1/2}\|v\|_{H^{1/2}},\qquad
  \|v\|_1\le C\epsilon^{(s+1)/2}\|v\|_{H^{1/2}}
\]
by \(H^{1/2}\hookrightarrow L^{2s/(s-1)}\) and Hölder. A rescaled smooth compactly supported cap bump has squared energy \(O(\epsilon^{s-1})\) and integral of order \(\epsilon^s\). Therefore the static single-cap compliance \(m_\epsilon=\int t=\|t\|_A^2\) is bounded above and below by positive constants times \(\epsilon^{s+1}=\epsilon^n\). Positivity of the *mass* and the upper bound \(\|t\|_1=O(m_\epsilon)\) suffice for convergence to a point mass; pointwise positivity of \(t\) is unnecessary.

For \(h_0=q(p_1)t_1+q(p_2)t_2\) in the disjoint cap spaces, the conormal variation and the \(A_k-A_0\) perturbation cost \(O(\epsilon^{(s+3)/2})\) in the dual form norm. The separated cross-cap term uses a smooth kernel and costs \(O(\epsilon^{3(s+1)/2})\). The compressed perturbation of the form has relative norm \(O(\epsilon)\). Thus \(\|h-h_0\|_A=O(\epsilon^{(s+3)/2})\), \(\|h-h_0\|_1=O(\epsilon^{s+2})\). Classical Dirichlet Poisson kernels and their spatial derivatives on compact cavity subsets give convergence after dividing by \(m_\epsilon\).

For each \(0<r<a\), the real analytic zonal interior Poisson kernel has nonzero sufficiently high spherical-harmonic coefficients since the fixed-argument Bessel functions have positive leading large-order asymptotics. Its latitude zeros form a finite set. For two nonparallel unit axes, imposing a latitude for each restricts the sphere to an affine plane of codimension two, whose intersection with \(S^{n-1}\) is empty, a point, or a copy of \(S^{n-3}\). When \(q(p_1),q(p_2)\) are independent over \(\mathbb R\) these are exactly the two simultaneous scalar conditions at any interior common zero. Real analytic stratification, combined with the dimension of the radius fibers, bounds the dimension of the common zero set by \(n-2\). On compact interior subsets it is \(H^1\)-polar by covering each smooth stratum with relatively compact charts and using logarithmic normal cutoffs. No finite total length bound near the sphere or the apertures is needed. Its complement is path connected. The exterior assertion uses the separate [all-dimensional isolated-ball result](soft-disk-angular-fibers.md).

For each *fixed* screen aperture size, the solid inclusions give Dirichlet Mosco convergence by zero extension, density away from the two smooth faces and codimension-two rims, and uniqueness of the connected limiting screen exterior. The truncated outgoing boundary form has its usual Gårding estimate. Normalizing any divergent sequence of physical fields therefore contradicts strong \(L^2\) compactness. Thickness can then be made sufficiently small to preserve the normalized profile on a growing compact exhaustion with \(o(m_\epsilon)\) errors. No fixed joint aperture/thickness rate has been shown.

For a wandering discrepancy component, the real Dirichlet quadrature is nontrivial on every open patch by independence of the incident phases. Its zero extension can be normalized in \(L^2\), giving fixed total gradient norm \(k\) irrespective of the particular component or of its native amplitude. A uniform remote nonzero annulus confines all rivals by the first-hit argument. The accessible limiting nonzero exterior excludes all but vanishing volume outside the limiting ball. Faber–Krahn leaves a fixed positive discrepancy volume, hence some nonzero point of the interior limiting field lies in the limsup of the discrepancies. On this subsequence paths in compact nonzero sets, then finite ball covers, put every compact subset of the polar-set complement eventually inside that same chosen discrepancy. Strong \(L^2\) compactness preserves the normalized mass, and the \(L^{2n/(n-2)}\) bound makes the mass on the vanishing exterior volume tend to zero. The resulting nonzero \(H^1_0(B_a)\) weak eigenfunction solves the equation on all of \(B_a\) by local polar removability. That contradicts sealed nonresonance. Final containment leaves room only inside the shrinking volume of the native material; Faber–Krahn then rules out a distinct contained rival.

**Experiment outcome.** The changing discrepancies require neither perimeter bounds nor uniform native amplitude in their interiors. After normalization, compactness, stabilized test patches and local polar removability give the required contradiction. The area, cap traces, angular fibers and Sobolev exponents all extend the three-dimensional argument to every \(n\ge3\). This conclusion is for sound-soft rival components.

## Experiment 2. Nonparallel apertures with collinear physical phases

Choose ordinary aperture centers at distinct nonparallel points of the *same latitude* for the chosen incident direction, at which the sealed ball conormal is nonzero. The conormal is analytic in latitude and not identically zero; such points exist. By axial symmetry \(q(p_1)=q(p_2)\), so the normalized physical limit is one fixed complex phase times
\[
                 W(x)=P_a(x,p_1)+P_a(x,p_2).
\]
Whenever \(k^2>\lambda_1(B_a)\) is nonresonant, this real \(W\) changes sign in the cavity. For a positive first Dirichlet eigenfunction \(\varphi_1\), Green's identity for the two boundary masses gives
\[
       (\lambda_1-k^2)\int_{B_a} W\varphi_1
          =-\partial_\nu\varphi_1(p_1)-\partial_\nu\varphi_1(p_2)>0 .
\]
Hence \(W\) is negative somewhere. It is positive close to either source on the inward radius. Indeed all sufficiently high coefficients of the same-pole zonal harmonic series there are positive, and their sum tends to infinity as \(r\uparrow a\) by Fatou, since each Bessel ratio tends to one and the multiplicities do not decay. The field of the other separated source is smooth up to this boundary point with zero trace. A nontrivial sign-changing real Helmholtz field has a regular zero hypersurface patch, by the harmonic leading-term expansion or by avoiding its codimension-two critical nodal set along a sign-changing path. The limiting complex zero set here therefore has positive local \(H^1\) capacity.

There is a simple exact check in three dimensions. At \(ka=7\pi/6\), the monopole coefficient at the center gives \(W(0)=2/(4\pi a^2j_0(7\pi/6))=-7/(6a^2)\). This radius lies strictly between the first \(j_0\) zero and the first \(j_1\) zero (the latter solves \(\tan t=t\) in \((\pi,3\pi/2)\)); all higher first zeros are larger and the second \(j_0\) zero is \(2\pi\).

**Experiment outcome.** Two nonparallel holes alone genuinely permit a limiting zero hypersurface, even for the same prescribed traveling plane wave and a smooth spherical geometry. The example shows where the two-independent-phase proof fails. It establishes no second scattering obstacle.
