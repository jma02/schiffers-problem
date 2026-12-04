# An explicit strict one-wave frequency gain beyond the second disk dipole

Let \(t=j_{1,2}\), the second positive zero of \(J_1\). Define finite positive integers by
\[
 A(p)=10^{\,10^{4p+100}},\qquad B(q)=20{,}000{,}000+20{,}000q,\qquad
 p_0=1,\qquad p_{i+1}=B(A(p_i))\quad(0\le i<3).
\]
Set \(M=A(p_3)\). Then there is a filled-set Hausdorff neighborhood of the planar disk \(B_R\) in which **one prescribed traveling plane wave determines each \(C^2\) filled Jordan host against all admissible sound-soft rivals, for every incidence and all**
\[
                         0<kR\le j_{1,2}+10^{-M-3}.
\]
The frequency gain is explicit and extremely small. The Hausdorff neighborhood is existential. The larger gain \(10^{-8}\) has separate geometric and spectral exclusions but remains unverified for unrestricted rivals. [Quantitative bounds at the larger gain](dipole-hole-gap.md) · [Spectral cluster at the larger gain](dipole-boundary-loops.md)

## 1. A nine-mode chamber would have to transmit a vanishing quasimode

The chamber assertion is the following. In the unit disk there is no smooth connected Dirichlet chamber with a physical real two-plane at \(k^2=\mu+\delta\), \(\mu=t^2,\ 0<\delta\le10^{-M}\), if every nonzero physical phase has at least seven nodal domains with access to open sign sectors of the outer boundary and one phase has eight such domains. This condition is intrinsic to the real and imaginary parts of a **single** complex wave.

The eight-domain phase and its independent companion supply nine low-energy modes. In their span a unit trial can be chosen perpendicular to all eight strictly lower free-disk modes; its projection to the disk dipole eigenspace gives a real unit dipole \(\phi\) and \(\Phi\in H^1_0(\Omega)\) with \(\|\Phi-\phi\|_{H^1(B)}\le4\sqrt\delta\). The dipole's diameter and first positive nodal circle divide the disk into four cells.

The pressure-loop estimate forces \(\lambda_7(\Omega)>\mu-21500\delta\). Discard any one of the eight physical nodal domains. A combination \(v\) of the other seven individually normalized pieces, orthogonal to the six lowest chamber modes, satisfies
\[
 \|v\|_2=1,\quad \|v\|_\infty\le4,\quad \|\nabla v\|_2<8,\qquad
 \|(-\Delta_\Omega-\mu)v\|_{H^{-1}(\Omega)}\le147\sqrt\delta .
\]
Every one of the eight nodal domains reaches the outer wall, so filling holes of the discarded domain preserves this zero. The simply connected filling and the Koebe inradius inequality then give a radius-\(0.001\) zero ball in one canonical cell, staying at least \(0.001\) from the dipole interfaces. [Pressure loops](dipole-boundary-loops.md) · [Quasimode and filled-domain proof](dipole-quasimode-transmission.md)

On a connected graph between the four cells, each edge carries an actual normalized chamber eigenfunction \(w\) at eigenvalue at most \(k^2\) with \(\|\operatorname{Tr}w\|_{L^2(e)}>0.00025/3\). This comes from the ninth-eigenfrequency bound \(t+0.019\) for all disconnecting cuts and the harmonic projection estimate on their fixed pieces. The witnesses may differ on different edges. [Complete-cut calculations](quantitative-dipole-cuts.md) · [Positive spanning links](dipole-interface-links.md)

## 2. Two uniform estimates on the fixed cell graph

Below, a seed means a physical ball of radius \(10^{-42}\) lying in a canonical cell with center at distance at least \(10^{-42}\) from its cell boundary. Its size is the \(L^2\) norm of \(v\) on that ball. We can shrink the known zero ball to this radius. The same \(v\) and \(\phi\) are used at every step.

**Inside one cell.** For every integer \(p\ge1\), if the seed size and \(\delta\) are each at most \(10^{-A(p)}\), the \(L^2\) norm on the *entire* cell is less than \(10^{-p}\). To verify the elementary rounding, apply the [interior inverse estimate](dipole-interior-propagation.md) with \(\tau=10^{-p}\). Its parameters obey
\[
 D\ge10^{-2p-46},\quad r\ge10^{-2p-48},\quad
 H\ge10^{-6p-146},\quad N\le10^{2p+49},\quad
 \epsilon\ge10^{-2p-50}.
\]
In that estimate \(T=(\tau/3000)^{2^N}\), so \(-\log_{10}T\le(p+4)2^{10^{2p+49}}\). The decimal exponents required for \(rT/4\) and \([TH^2\epsilon^3/(600000r^2)]^2\) are both at most \(2(p+4)2^{10^{2p+49}}+1000(p+1)<A(p)\). This proves the stated common input bound. The interior proof uses mollification with the protected dipole to recover a small free Helmholtz residual, harmonic three-ball propagation along a polar path, and the \(L^\infty\) bound to include the narrow strip along the edges.

**Across one live edge.** For every integer \(q\ge1\), if the whole preceding cell norm and \(\delta\) are both at most \(10^{-B(q)}\), the next cell contains a seed of size less than \(10^{-q}\). To see this, set \(s=10^{-q}\) and \(E=10^{-1100000}s^{1000}\) in the [live-trace flux estimate](dipole-live-flux.md). The required old cell and excess upper bounds are \(10^{-50}E^2\) and \(10^{-600}E^{18}\); their decimal exponents are \(2{,}200{,}050+2000q\) and \(19{,}800{,}600+18000q\), both below \(B(q)\). The underlying bounds are the [local free approximation](dipole-edge-approximation.md) and [conormal observation on a short interval](dipole-edge-conormal.md). They apply on a straight interface and, in logarithmic polar coordinates, on the circular interface. The resulting seed radius and clearance are at least \(10^{-42}\). These estimates do not require any pointwise lower bound for the conormal of the competing obstacle.

## 3. Termination and transfer to the scattering problem

Begin in the exact zero ball and assume \(0<\delta\le10^{-M}\). The interior estimate gives whole-cell norm less than \(10^{-p_3}\). On each incident live edge this is enough for a seed of size less than \(10^{-A(p_2)}\) on the other side, since \(p_3=B(A(p_2))\). Applying the interior estimate there gives norm less than \(10^{-p_2}\). A second edge gives whole-cell norm less than \(10^{-p_1}\) and a third gives less than \(10^{-p_0}\). The inequalities on \(\delta\) at these later steps all follow from the same bound \(\delta\le10^{-M}\). Every vertex of a connected four-vertex graph is at distance at most three from the initial one. Hence all four cell norms are less than \(0.1\). Their squares sum to less than \(0.04\), contradicting the unit norm of \(v\). This proves the chamber assertion.

At equality \(k=t\) the [endpoint argument](disk-dipole-endpoint.md) gives the exclusion directly. For the scattering conclusion use the [single-wave disk pressure atlas](disk-frequency-atlas.md), the [all-phase sign check](disk_dipole_phase_check.py) and [outer containment and shape convergence](hausdorff-one-wave-near-disk.md). If no common Hausdorff neighborhood existed, matching hosts approaching the disk would have strictly buried rivals and the indicated sign counts in the endpoint frequency band. Rescale their enclosing disks of radii \(R(1+o(1))\) to unit size, preserving the phase counts. Since \((t+10^{-M-3})^2-\mu<0.016\,10^{-M}\), there is strict room for the enclosing-radius factors. The subcritical range is already covered by the atlas. Equivalently, pass to a convergent subsequence of frequencies and incidences in the positive compact band, transfer the finite strict sign witnesses, and apply the chamber bound eventually. At low frequencies the existing capacity bound supplies a common neighborhood.

**Verification.** On the explicit closed interval \([7.01558,7.01559]\) every real projection has twelve strict cyclic sample signs and one fixed projection has fourteen. This interval contains \(|kR-t|\le3\cdot10^{-6}\), leaving room for the frequency shift in the transfer step. The Bessel counts, sign margins, sublevel areas, cut gaps and lower spectral cluster estimates are checked with Arb. The recurrence represents finite integers. Its inequality directions can be checked without constructing a tower-sized integer or enumerating possible chambers. [Independent sign certificate](disk-dipole-sign-band.md) · [Scalar bounds and composition checker](dipole_tower_check.py) · [Independent composition audit](dipole-tower-audit.md)

**What worked.** The measured signs provide an exactly vanishing open ball for a quasimode that is normalized across the whole chamber. A finite strength of transmission across some three interfaces follows from the explicit cut spectrum. These two facts allow a prescribed sequence of four local smallness bounds to close the contradiction.

**Limit of the constants.** The repeated three-ball estimates and the small scale chosen for locating useful trace produce the large tower. This is an explicit exclusion interval, far smaller than any interval that could be resolved by ordinary floating-point frequency sampling. The theorem does not quantify the permitted Hausdorff deformation or solve the arbitrary-host one-wave problem.
