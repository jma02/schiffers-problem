# Counting chamber modes along closed current trajectories

Let \(C\) be a bounded planar nonzero chamber for a prescribed incident plane wave. Write \(U=\rho e^{i\theta}\) locally, \(J=\rho^2\nabla\theta\), and take the single-valued stream function \(\nabla\psi=(-J_2,J_1)\) of the zero-extended chamber current. The counting argument applies at every wavenumber and every obstacle size. It permits stationary points elsewhere in the chamber. Almost every fluid point of \(C\) belongs to an open annulus of regular closed trajectories. [Spatial return theorem](316-primitive-flow.md)

Choose a closed subannulus compactly inside one such family, bounded by the stream values \(a,b\). Use \(L=b-a>0\), let \(m\ge1\) be the number of phase turns in one trip around a trajectory, and let \(B=\sup\rho^2\) on this subannulus. In particular, \(L\) is the current flux across a transverse segment from one boundary to the other. Count
\[
 D(L,B,m)=\#\left\{(j,n)\in\mathbb N_{\ge1}\times\mathbb Z:
        (\pi B j/L)^2+(n/m)^2\le1\right\}.
\]
For any finite collection of such subannuli with disjoint interiors in \(C\),
\[
           N_C^{<}(k^2)\ge\sum_i D(L_i,B_i,m_i),
           \qquad N_C^{\le}(k^2)\ge 2+\sum_i D(L_i,B_i,m_i).
\]
The boundary value of the lattice inequality is included. The physical quadratures give the two additional modes. An observed closed tube therefore charges the mode count even if the winding divisor on the *whole* chamber is only one. Previous local use of phase and stream coordinates concerned rigidity of separated solutions. [Earlier coordinate equation](152-levels.md) · [Whole-chamber winding bound](../../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

**Proof.** On the annulus put \(s=\psi\) and \(t=\theta/m\bmod 2\pi\), taking a smooth root of the phase map. It exists because the phase degree on the generator is \(m\), orienting each orbit by the current. On each orbit \(t\) is strictly increasing and has degree one, so \((s,t)\) gives global cylinder coordinates. The coordinate gradients are orthogonal. Their lengths are \(|J|\) and \(|J|/(m\rho^2)\), and the absolute Jacobian is \(|J|^2/(m\rho^2)\). The amplitude equation \(-\Delta\rho=(k^2-|\nabla\theta|^2)\rho\), tested against \(\rho|f|^2\), gives for a profile vanishing at \(s=a,b\)
\[
  \int_C (|\nabla(\rho f)|^2-k^2|\rho f|^2)
    =\int_a^b\int_0^{2\pi}
       \bigl(m\rho^4|f_s|^2+m^{-1}|f_t|^2-m|f|^2\bigr)\,dt\,ds .
\]
The trial on the left is extended by zero. Bound \(\rho^4\le B^2\) on the right. The resulting form is diagonal on \(\sin(\pi j(s-a)/L)e^{int}\). The span of the counted modes has nonpositive shifted energy. Distinct annuli add by disjointness. The whole finite trial space vanishes on an open subset of \(C\), since the supports are compactly contained in it. A nonzero vector orthogonal to all strictly lower Dirichlet modes would have to attain equality and be an eigenfunction at \(k^2\). Unique continuation forbids this. Projection onto the lower eigenspaces is injective, proving the claim.

**Consequences for the last rival.** At \(kR\le2.367\) the witnessing native chamber in the five-mode polygon has at most three strictly lower modes. Thus every compact regular orbit annulus in it satisfies the following strict bounds:

| Turns per spatial return \(m\) | Necessary upper bound for \(L/B\) | Modes that would exceed the budget at equality |
| --- | --- | --- |
| \(1\) | \(4\pi\) | \(j=1,2,3,4\), all at \(n=0\) |
| \(2\) | \(2\pi\) | \((j,n)=(1,0),(1,\pm1),(2,0)\) |
| \(m\ge3\) | \(\pi/\sqrt{1-4/m^2}\) | \(j=1,\ n=0,\pm1,\pm2\) |

The sum of the counts of *different disjoint* annuli cannot exceed three, either. If the rival fits in a disk of radius \(5.05/k\) with arbitrary center, replace this total budget by two, by the independent two-disk comparison. These restrictions still apply if only an upper bound for \(B\) is available. In particular, the planar Dirichlet heat-kernel estimate gives \(B\le e k^2\int_C |U|^2/(4\pi)\). A transverse arc alone gives \(L\); using a maximum from just that arc in place of the tube maximum would not justify the test. [Five-mode enclosure](231-list-two.md) · [Two-disk count](315-two-disks.md) · [Heat-kernel estimate](310-opposite-caps.md)

**All regular stream levels together.** On almost every height in \(\psi(C)\), the entire level *in the chamber* consists of finitely many closed regular orbits. Interior Sard excludes critical heights. On a countable compact exhaustion the coarea formula shows that the nonperiodic set, of area zero by the return theorem, has zero length on almost every level. A nonperiodic point there would contribute a full local orbit segment of positive length. Coarea once more gives
\[
 \psi_*\bigl(|J|^2/\rho^2\,dx\bigr)
       =2\pi n(s)\,ds,\qquad n(s)=\sum_{\gamma\text{ at }s}m_\gamma .
\]
Indeed the line integral on each orbit is \(\int_\gamma |J|/\rho^2\,d\ell=2\pi m_\gamma\). The total energy is finite, hence the number of orbits is finite almost everywhere. Since \(C\) is connected, almost every intermediate height is attained and \(n(s)\) there is a positive multiple of the winding divisor \(g\) of \(C\). With \(\Phi=(2\pi)^{-1}\int_C|J|^2/\rho^2\), any interval \(I\subset\psi(C)\) therefore satisfies
\[
 \big|\{s\in I:n(s)=g\}\big|\ \ge\ 2|I|-\Phi/g .
\]
At each such regular height there is exactly one orbit and it returns in \(g\) turns. This handles infinitely many complementary components of \(C\) without assigning stream values to individual boundary points.

The estimates apply in particular to the chambers of the inclusion-minimal candidate witnessing the finite-list length. The local comparison field \(J_1(kr)e^{i\vartheta}\) on its punctured first nodal disk illustrates the remaining possibility. Every regular orbit makes one turn and the disk has exactly one strictly lower mode and two at \(k^2\). Removing its center preserves the planar Dirichlet spectrum. This example has angular illumination. Reaching unconditional uniqueness still requires a consequence of the prescribed traveling plane that excludes this spectral configuration for a physical scattering chamber. On two disk eigenfields with unequal real and imaginary amplitudes, direct integration in physical coordinates reproduces the cylinder form above. [Numerical check in both coordinate systems](316-stream-check.py)
