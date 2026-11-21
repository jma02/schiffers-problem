# One-wave enclosure in the invariant eigenspace

## Experiment 1. Exploit a symmetry that fixes the incident direction

Let two sound-soft obstacles share a compact group \(K\) of Euclidean isometries fixing a common point and the direction \(d\); use that point as origin. Let a \(K\)-invariant bounded open container \(\Omega\) contain both obstacles and any filled pockets of their union, with margin. Write \(\lambda_j^K(\Omega)\) for the Dirichlet eigenvalues of the Laplacian restricted to \(K\)-invariant functions, counting multiplicity. If \(\lambda_3^K(\Omega)>k^2\), one incidence at \(d\) distinguishes the two obstacles.

To prove this, suppose different obstacles have equal data. Their fields agree on \(G\), the unbounded common exterior. Choose a true exterior \(E\) for which \(F=E\setminus\overline G\) is nonempty. It is a bounded invariant open set. The field is invariant by uniqueness of the direct problem, since each transformation fixes the incident plane wave. Both real components restricted to \(F\) are Dirichlet eigenfunctions at \(k^2\) in \(H^1_0(F)\), by truncation of their positive and negative parts at the zero boundary trace. They are real-linearly independent even on any one connected component of \(F\), by continuation in the true exterior and the traveling plane wave at infinity. Thus \(\lambda_1(F)<k^2\) by simplicity of the ground state on that component and the variational principle. Choose a nonnegative ground state on \(F\) and average it over \(K\) with normalized Haar measure. The average is nonzero by positivity and preservation of its integral. It is an invariant eigenfunction at \(\lambda_1(F)\), orthogonal to both components at \(k^2\). The three functions extended by zero to \(\Omega\) give \(\lambda_3^K(\Omega)\le k^2\) by the min–max principle.

For \(N=2\) take reflection across the line through the center of a disk \(B_R\) parallel to \(d\). For \(N\ge3\) take all proper rotations around the \(d\)-axis through the center of \(B_R\). In both cases the invariant spherical harmonics have exactly one member per angular degree. In dimension two these are the cosines. In higher dimensions an invariant homogeneous polynomial of degree \(\ell\) is a linear combination of \(x_1^{\ell-2j}|x'|^{2j}\) in coordinates \(d=e_1\), and harmonicity determines the coefficients recursively from the first. The radial eigenvalues are \(j_{\alpha+\ell,n}^2/R^2\), \(\alpha=(N-2)/2\). Bessel zero interlacing and monotonicity in order show that the first three invariant eigenvalues have degrees \(0,1,2\), all with radial index one. In particular \(j_{\alpha+2,1}<j_{\alpha,2}\): at \(j_{\alpha+1,1}\) the recurrence gives \(J_{\alpha+2}=-J_\alpha>0\), and at \(j_{\alpha,2}\) it gives \(J_{\alpha+2}=2(\alpha+1)J_{\alpha+1}/r<0\). [Bessel zero ordering](https://dlmf.nist.gov/10.21)

Consequently the sufficient common-ball bound is
\[
kR<j_{N/2+1,1},
\]
giving approximately \(5.1356\) in the plane and \(5.7635\) in three dimensions. For \(N\ge3\), the [rotational symmetry recovery](zonal-data.md) forces every competitor of one axial true obstacle with axial incidence to share the rotations. Its proof needs no geometry prior on the competitor. The common enclosure is still an extra condition in this experiment.

**What worked.** Restricting the min–max principle to the symmetry sector of the *measured total field* preserves the rank-two real eigenspace while removing the other copies of the first angular mode. This works with the same one incident direction throughout.

**Where it stops.** An arbitrary nonzonal datum in higher dimensions supplies no such continuous stabilizer. The plane reflection conclusion here assumes both candidate shapes have that reflection.

## Experiment 2. Improve the one-sided three-dimensional size theorem

In three dimensions any true sound-soft obstacle contained in a ball of radius \(a_{\mathrm{phys}}\) with \(ka_{\mathrm{phys}}\le13/20\) is determined among all admissible obstacles by one prescribed wave. If the true obstacle has axial symmetry about its incidence axis, the sufficient bound increases to \(ka_{\mathrm{phys}}\le7/10\) with the enclosing ball centered on that axis. Both constants are uniform over the corresponding true shapes.

Normalize \(k=1\) with dimensionless radius \(a=ka_{\mathrm{phys}}<1\). Write \(w\) for the scattered field, extended by the negative plane wave inside the true obstacle. Let \(t=a/(1-a)\). From the polynomial coercivity and harmonic cutoff calculation in the [earlier size proof](half-wavenumber-radius.md),
\[
\|w\|_{H^1(B_1)}^2\le \frac94\,4\pi(t+2a^2/3),
\qquad
\|\nabla\chi\|_2^2=4\pi t.
\]
Those two estimates use only \(a<1\). The cutoff satisfies \(\chi=1\) on \(B_a\), is radial, and vanishes beyond \(B_1\). For a point with \(L=|x|\ge R>1\) and integration radius \(r\le1\), put \(s=|x-y|\) on \(|y|=r\). Direct integration in the polar cosine gives
\[
\operatorname{avg}_{|y|=r}s^{-2}
=\frac{1}{2Lr}\log\frac{L+r}{L-r}
\le\frac{1}{L^2-r^2},\qquad
\operatorname{avg}_{|y|=r}s^{-4}=\frac1{(L^2-r^2)^2}.
\]
The bound follows from \(\operatorname{arctanh}z=\int_0^z(1-\xi^2)^{-1}d\xi\le z/(1-z^2)\). The outgoing kernel obeys \(|\Phi|^2+|\nabla_y\Phi|^2=(2s^{-2}+s^{-4})/(16\pi^2)\). Insert the spherical averages into the same once-integrated Green cutoff identity and Cauchy–Schwarz estimate as in the earlier size proof. The result is
\[
\sup_{|x|\ge R}|w(x)|^2
\le \frac94\,t(t+2a^2/3)
\left(\frac2{R^2-1}+\frac1{(R^2-1)^2}\right).
\]
This increases with \(a\). At \((a,R)=(13/20,89/20)\) the right hand side is less than \(0.976\), and at \((7/10,11/2)\) it is less than \(0.972\); these are rational inequalities. In each case the incident field has modulus one, so no equal-data rival can reach radius \(R\), by approaching its outermost point through the common exterior. Thus \(B_R\) is a common enclosure.

For the first case its third ordinary Dirichlet eigenvalue exceeds one because \(89/20<j_{3/2,1}\). For an elementary check, \(r=89/20\) lies between \(\pi\) and \(3\pi/2\), and \(j_1(r)=(\sin r-r\cos r)/r^2>0\): writing \(z=3\pi/2-r>0.26\), its numerator is \(\cos z(r\tan z-1)>0\). Its first positive zero is in \((\pi,3\pi/2)\), by the same numerator or interlacing. For the second case the invariant third eigenvalue exceeds one because \(11/2<j_{5/2,1}\). Indeed \(j_2(11/2)>0\) by the explicit numerator \((3-r^2)\sin r-3r\cos r\) and \(-\sin(11/2)>2/3\) (Taylor's sine bound at \(2\pi-11/2\)). Also \(j_2(2\pi)<0\), and the second positive zero of \(j_2\) exceeds \(2\pi\) by interlacing twice from \(j_0\). Apply the ordinary rank-two argument in the first case and Experiment 1 in the second.

**What worked.** Averaging both inverse powers of distance over each integration sphere keeps enough of the angular cancellation in the kernel bound to enlarge the shape-independent size window. The actual estimates average squared magnitudes, so no phase assumption on \(w\) is needed.

**Where it stops.** The cutoff's energy diverges as \(a\) approaches one from below. These constants provide sufficient radii; the calculation gives no necessary size bound.
