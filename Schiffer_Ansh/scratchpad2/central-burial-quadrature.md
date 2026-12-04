# A radius-one-half guard for arbitrary rivals using one measured wave

At every \(7\le k\le7.536\), the one-plane-wave far field of the unit sound-soft disk has a uniform positive distance in \(L^2(S^1)\) from those of **all** admissible rivals in \(\overline B_{0.50}\), including disconnected rivals. The distance is uniform in incidence and frequency. The same holds with a possibly smaller gap for every sufficiently near-disk true filled Jordan wall. The two separation constants (gap and true-wall neighborhood) are qualitative. The buried radius and frequency interval are explicit.

This strengthens the radius \(0.30\) [coercive guard](central-burial-flux.md). At the new guard radius \(\rho=0.505\), the interior form \(a_k(w,w)=\int_{B_\rho}(|\nabla w|^2-k^2|w|^2)\) has just one negative Dirichlet direction. The two real quadratures of one physical wave let us remove it. In particular the first two disk frequencies satisfy
\[
    j_{0,1}<3.53<7\rho\le k\rho\le7.536\rho<3.81<j_{1,1}.
\]

## 1. Selecting a quadrature while retaining a boundary constraint

Let \(U_j\) be the complex total for a proposed rival \(K_j\subset\overline B_{0.50}\) at frequency \(k_j\), extended by zero. For a real quadrature \(u_j=\Re(e^{-i\alpha_j}U_j)\), let \(h_j\) be the real free interior Helmholtz solution on \(B_\rho\) with the same guard trace. The free interior solution map is bounded uniformly on this compact pole-free band. Let \(e_1\) span the first real Dirichlet eigenfunction on \(B_\rho\). The quantity
\[
                    \int_{B_\rho}(u_j-h_j)e_1
\]
is one homogeneous real linear function of \((\cos\alpha_j,\sin\alpha_j)\). Choose a unit vector annihilating it. For this projection \(u_j-h_j\in H^1_0(B_\rho)\) lies in the positive spectral subspace. Green's identity then implies
\[
 {\cal E}_\rho(u_j)
  :=\int_{S_\rho}u_j\,[\partial_r u_j-\Lambda_0(k_j)u_j]\,ds
   =a_{k_j}(u_j-h_j,u_j-h_j)\ge0.                               \tag{1}
\]

Suppose now that the complex far fields of the rivals converge in \(L^2(S^1)\) to the unit disk fields with convergent frequencies and directions. After extraction \(\alpha_j\to\alpha\). The selected real fields have bounded \(L^2(B_1)\) norms. To see this, suppose those norms diverge and divide each selected field by its norm. Local Dirichlet Caccioppoli gives energy bounds in \(B_1\) and smooth compactness off the centrally buried material. A real part of an outgoing scattered field has an incoming part: subtract an entire Herglotz wave with that incoming far-field amplitude to make its remainder outgoing. The Herglotz density is a bounded fixed-frequency scalar multiple of a reflected and conjugated scattering amplitude, including the unit phase. It therefore converges in \(L^2(S^1)\), and after normalization its Herglotz field tends to zero in every local smooth norm. Its outgoing remainder is controlled on the exterior by its trace on \(r=0.7\) and fixed-sphere outgoing solvability. Thus the normalized fields converge smoothly near and outside \(r=1\), and their exterior limit vanishes by Rellich. Continuation gives zero on \(r>0.50\). This scalar decomposition and compactness use only the measured complex far fields. [Incoming cancellation and fixed-sphere argument](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/a-measured-gap-for-arbitrary-buried-scatterers.md)

The normalized fields converge weakly in \(H^1(B_1)\) and strongly in \(L^2(B_1)\) to a unit \(u\) supported in \(\overline B_{0.50}\). Its Dirichlet energy is at most \(k^2\), by the boundary energy identity on \(B_1\) whose trace term tends to zero. The normalized \(h_j\) tend to zero by smooth convergence on \(S_\rho\) and the pole-free free solution map. Passing the selection identity to the limit gives \(u\perp e_1\) in \(H^1_0(B_\rho)\), with orthogonality in \(L^2(B_\rho)\). The second disk eigenvalue exceeds \(k^2\), contradicting the unit norm.

For the resulting bounded scalar fields the same fixed-sphere compactness, now without normalization, gives smooth convergence near \(S_\rho\) to the selected real quadrature of the disk field continued inward. Its exterior is identified from the known incident, Herglotz, and outgoing far fields. Passing to (1) forces \({\cal E}_\rho(\Re(e^{-i\alpha}U_B))\ge0\).

## 2. Every limiting disk quadrature violates the constraint

Rotate the incident direction to zero and let \(j=J_n(k)\), \(y=Y_n(k)\), \(x=k\rho\). Define
\[
 S_n=\frac{jy-j^2Y_n(x)/J_n(x)}{j^2+y^2},\qquad
 e^{i\psi_n}=i^{n+1}\frac{j-iy}{\sqrt{j^2+y^2}} .
\]
Because of reflection symmetry of the reference disk the \(n\)-th term is a cosine harmonic times a real radial factor with constant phase \(\psi_n\). The Wronskian calculation for the [complex flux](central-burial-flux.md) therefore gives
\[
 {\cal E}_\rho(\Re(e^{-i\alpha}U_B))
   =-4\sum_{n\ge0}m_nS_n\cos^2(\psi_n-\alpha),
       \qquad m_0=1,\quad m_n=2\ (n\ge1).
\]
For \(n\ge4\), \(S_n\ge0\) by the strict increase of \(Y_n/J_n\) from \(x\) to \(k<j_{n,1}\). For \(0\le n\le3\) use \(S_n\ge-1/2-|Y_n(x)/J_n(x)|\); none of these guard values \(J_n(x)\) vanish on the frequency band.

Keep the two positive weights \(w_8=2S_8,w_9=2S_9\). Their corresponding unit plane vectors \(p_n=(\cos\psi_n,\sin\psi_n)\) satisfy
\[
 |p_8\cdot p_9|=\frac{2}{\pi k|H_8^{(1)}(k)||H_9^{(1)}(k)|}
\]
by the adjacent-order Wronskian. The smallest eigenvalue of \(w_8p_8p_8^T+w_9p_9p_9^T\) is at least \(\min(w_8,w_9)(1-|p_8\cdot p_9|)\). Subtracting the four possible low-order losses leaves a lower bound greater than 10 on all 536 closed boxes of width \(0.001\). Thus the limiting real flux is below \(-40\) for every phase, contradicting (1). [Arb checker](central_quadrature_flux_check.py)

Compactness rules out any sequence of shrinking far-field errors, giving the positive uniform gap. Convergence of the exterior scattering fields of filled-Hausdorff near-disk Jordan hosts transfers this to actual nearby hosts by the triangle inequality. [Folded-host exterior convergence](hausdorff-one-wave-near-disk.md)

## What worked and what limits the argument

The selected real phase eliminates one negative free-disk eigenfunction. The two consecutive high harmonics test all possible selected phases uniformly. At a larger guard where the dipole pair has entered the negative spectrum, a single real constraint does not remove all negative modes. This computation does not assign a numerical value to the resulting far-field separation.
