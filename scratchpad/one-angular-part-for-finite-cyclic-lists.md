# One angular part identifies cyclic solids in an arbitrarily long cylinder

Write \(\mathbb R^n=\mathbb R^2_y\times\mathbb R^{n-2}_z\), \(n\ge2\), and choose the spatial origin on the common rotation axis. Fix an integer \(M\ge2\). Let \(g\) rotate the \(y\)-plane by \(2\pi/M\) and fix \(z\). Consider bounded, compact regular closed sound-soft solids with connected exteriors, each invariant under \(g\), all contained in the closed cylinder \(|y|\le a\). The solids may cross, have many components, or have arbitrarily large extent in \(z\). Fix any plane wave with \(d_y\ne0\).

Set \(q=\lfloor M/2\rfloor\). For any angular or spatial function write \(Tf(x)=f(g^{-1}x)\) and
\[
    \Pi_q f=M^{-1}\sum_{h=0}^{M-1}e^{2\pi i qh/M}T^h f .
\]
This retains angular Fourier orders \(m\equiv q\pmod M\). Put \(j_{q,1}\) for the first positive zero of \(J_q\). **The single measured function \(\Pi_q u^\infty(\cdot;k,d)\) identifies each solid in this whole class whenever \(ka\le j_{q,1}\).** In three and higher dimensions there is no axial length bound. In particular \(M\ge 2\lceil ka\rceil\) suffices since \(j_{q,1}>q\) for \(q\ge1\). The group order only needs to grow linearly with the transverse electrical radius. Any two candidates with a common cyclic subgroup satisfying the test can be excluded pairwise in a finite list; the subgroup and axis may be different for different pairs if the full column is recorded.

Because the obstacle is invariant, \(\Pi_q U\) is its physical total for the entire incident field
\[
  P_q(x)=M^{-1}\sum_{h=0}^{M-1}e^{2\pi i qh/M}e^{ik(g^h d)\cdot x}.
\]
The \(M\) directions are distinct and the coefficients are nonzero. This finite sum has a positive limiting mean square over expanding balls, by termwise integration. In particular it cannot decay uniformly at infinity. Angular projection preserves outgoing radiation and acts on the far field by the same formula. Equality of the measured functions therefore implies equality of the two projected totals on the unbounded component \(G\) of the joint exterior.

For distinct regular closed solids orient them so that the second contains an open material ball in the exterior \(E_1\) of the first. A component \(C\) of \(E_1\setminus\overline G\) contains this ball. It is bounded and stays in the transverse cylinder: every point outside the cylinder can join infinity while avoiding both obstacles. The variational discrepancy argument gives \((\Pi_q U_1)|_C\in H^1_0(C)\) with eigenvalue \(k^2\). The trace argument uses matching and the homogeneous wall conditions and is linear in the fields. It applies separately to the real and imaginary parts of the projected incidence. The restriction is nonzero by unique continuation in \(E_1\) and the behavior of \(P_q\) at infinity. [Chamber construction and variational traces](finite-waves-for-arbitrary-regular-closed-solids.md)

Take the union \(W\) of the distinct components in the finite orbit \(g^h C\). Extend \((\Pi_q U_1)|_W\) by zero to obtain \(v\in H^1(\mathbb R^n)\). Summing the chamber identities gives \(\|\nabla v\|^2=k^2\|v\|^2\). The union is \(g\)-invariant, so \(\Pi_q v=v\). For almost every \(z\), \(v(\cdot,z)\in H^1_0(B_a^2)\) and contains only Fourier orders \(m\equiv q\bmod M\), all with \(|m|\ge q\). The lowest transverse disk eigenvalue in that space is \(j_{q,1}^2/a^2\), by separation of angular Fourier modes and monotonicity of their radial Rayleigh forms. The angular energy \(q^2/\rho^2\), integrated for \(0<\rho<a\), also gives the strict inequality \(j_{q,1}>q\) on the unit disk. Integration in \(z\) yields
\[
   k^2\|v\|^2
   \ge (j_{q,1}/a)^2\|v\|^2+\|\nabla_z v\|^2.
\]
This excludes every strict subthreshold collision. For \(n>2\) equality forces \(v\) to be independent of \(z\), impossible for a nonzero square-integrable function on the infinite cylinder. For \(n=2\) equality puts \(v\) in the ground eigenspace of the disk in that character sector. On the open chamber the physical projected field must then coincide with a finite sum of order \(q\) regular Bessel modes, continued analytically to the whole plane. Unique continuation in \(E_1\) gives the same equality out to infinity. The continued modes decay as \(O(|x|^{-1/2})\), in contradiction with \(P_q\) plus an outgoing field. This includes the empty candidate if it is admitted. [Bessel large-argument asymptotics](https://dlmf.nist.gov/10.17.E3)

For the two-candidate test no positive data gap is asserted. It applies, for example, to crossing finite arrays of \(M\)-fold copies in arbitrary axial positions and to nested arrays with arbitrarily narrow openings. A separate gap theorem allows a squeezed asymmetric outer candidate and a fixed positive burial depth. [Measured gap for buried obstacles](a-measured-gap-for-arbitrary-buried-scatterers.md)
