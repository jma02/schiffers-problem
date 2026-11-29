# Dipole chamber tests for two protected sectors

For the mixed oval with \(a=10^4\), the two real eigenfunctions at \(k^2=\lambda_2\) carry the ordinary dipole representation of \(D_{10}\). A silent traveling-wave insertion would provide two independent real physical fields spanning that eigenspace on the oval interior \(\Omega\). Their fixed complex combination \(v\) with rotation character \(e^{2\pi i/10}\) extends to the native exterior. In the component \(C\) containing \(\Omega\) of the intersection of all ten rotated native exteriors, continuation gives \(v(gx)=e^{2\pi i/10}v(x)\) for the generating rotation. Both \(\partial C\) and \(\partial\Omega\) are Dirichlet walls. Near \(\partial C\), comparison to a rotated native field at a nearest wall point yields \(|v(x)|\le M\,\mathrm{dist}(x,\partial C)\). Cutoffs in shrinking boundary collars therefore justify zero extension, including at intersections of native faces. The boundary is contained in finitely many smooth curves.

## A sharp radius obstruction

The two nonzero restrictions of \(v\) to \(\Omega\) and \(C\setminus\overline\Omega\) have disjoint supports after zero extension, with Dirichlet Rayleigh quotient \(k^2\) on their entire span. If \(C\subset B_R\), the second disk eigenvalue restricted to the dipole rotation character is thus at most \(k^2\). The allowed signed angular orders are \(1+10j\). All orders other than 1 have modulus at least 9 and frequency at least \(9/R\). Hence a necessary condition, already sharp for a pair of concentric dipole nodal circles, is
\[
 R\ge j_{1,2}/k\simeq 1.8309303 .
\]

The recorded six-harmonic unfiltered geometry fails this condition. Along each angular cell of a 240-cell partition of a fundamental 36-degree arc, the interval verifier finds one native rotation containing the full cell at physical radius 1.830. It takes the old radius \(a=1.771267921197018+0.0005\). For each witness it inscribes the entire angular cell in a sector throughout the old radial interval from \(a\) to 1.858. It bounds the relocated radius at \(a\) strictly below 1.830 and the far endpoint is fixed at 1.858. The intermediate value theorem proves coverage at every angle. The greatest certified lower-face upper bound for this record is 1.829207072 when rounded to nine decimals. The oval contains \(B_{0.99998}\), and exact rational Bessel-series sign tests give \(7.014/1.830>3.832/0.99998>k\), with \(j_{1,2}>7.014\). Consequently this finite geometry cannot produce identical far fields for any traveling incidence at the specified frequency.

~~~sh
python scratchpad/counterexample_mixed_character_sector_test.py scratchpad/counterexample_product_gap_control_unfiltered.json
~~~

The same program checks \(J_4(7.2)>0\) by rational arithmetic. For the comparison under the subgroup of five rotations, the first zero of \(J_4\) exceeds \(\sqrt{\pi^2+15.75}>5\) by comparison of the transformed radial equation on the unit interval, and consecutive zeros are spaced by more than \(\pi\). The sign at 7.2 therefore puts the first zero above 7.2. This bounds all non-dipole orders in the character \(m=1\bmod 5\) above the frequency of interest even for \(R=1.86\).

## An independent constraint on exposed switching corners

Take the common chamber under the full dihedral group, suppose it lies in \(B_{1.86}\), and remove the insert. On any reflection half-plane an odd dipole would be a ground state of the resulting Dirichlet domain. To see the spectral gap, enclose it in the concentric half-annulus \(r_0=0.99998<r<R=1.86\). Put \(p=\pi^2/(R-r_0)^2>13.34\). After the square-root radial transformation, the angular orders are the positive integers. Every second radial mode has energy at least \(4p\). For order two the radial potential is \(V=3.75/r^2\). Decompose a trial function into the first interval sine \(\phi\) and its orthogonal complement. Its energy is bounded below by the smaller eigenvalue of the matrix
\[
\begin{pmatrix}
p+3.75/[(r_0+R)/2]^2 & -M\\ -M & 4p
\end{pmatrix},\qquad M=\tfrac12(3.75/r_0^2-3.75/R^2)<1.334 .
\]
The first diagonal bound uses Jensen's inequality with weight \(\phi^2\). The off-diagonal bound follows by subtracting the midpoint of the range of \(V\). The matrix minus \(14.69 I\) is positive definite. Higher angular orders only increase the potential, so the half-annulus has at most one eigenvalue below \(14.69>k^2\). The claimed ground-state sign follows by domain comparison.

At any boundary corner lying strictly in the reflection half-plane and in an open rotated physical exterior, the corresponding physical representative extends this odd mode as a real analytic Helmholtz solution across the corner. The first nonzero homogeneous Taylor term is harmonic. A corner of interior angle \(\omega\in(0,\pi]\) on which that solution is zero, with fixed sign between the sides, requires \(\omega=\pi/m\) for a positive integer \(m\). Thus an exposed strictly obtuse corner rules out silence. At a tangential splice with \(\omega=\pi\), the nonzero first derivative forces both sides to lie on one analytic nodal arc. This test can be applied using any of the reflection axes that puts the vertex inside the chosen half-plane.
