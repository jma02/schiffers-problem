# At most one incident direction can have an entire real quadrature

Fix any nonempty admissible bounded \(C^2\) sound-soft obstacle in \(\mathbb R^n,\ n\ge2\), and \(k>0\). Write \(A_d\) for the far field at the real incident direction \(d\) and \(Jf(\omega)=\overline{f(-\omega)}\). Then
\[
 \#\{d\in S^{n-1}:\ A_d,\ JA_d
            \text{ are complex-linearly dependent}\}\le1 .
\]
This includes every interior Dirichlet eigenfrequency. Column dependence is equivalent to the existence of a nonzero real quadrature of the total field that extends to an entire Helmholtz solution. The entire extension on the physical wall has the form
\[
       V(x)=\cos(kd\cdot x+\phi)+H_0(x)=0,
\]
after normalization, where \(H_0\) is a real-valued Herglotz field with analytic angular density. The equivalence follows by comparing the incoming and outgoing coefficients of the real scattered quadrature, or by the zero-extension layer formula. [Proof and normalization](entire-phase-glancing-test.md)

## A real branch of the complex wall detects the atomic frequencies

Suppose \(V\) as above vanishes on a wall, and another entire field
\[
       W(x)=\sum_{v\in B}a_v e^{ikv\cdot x}+H_1(x)
\]
vanishes there too, where \(B\) is a finite set of distinct real unit vectors, \(a_v\ne0\), and \(H_1\) has \(L^1\) angular density. The argument also allows a real \(H_0\) with merely \(L^1\) angular density. There is a real hyperplane perpendicular to \(d\) on which the finite exponential sum in \(W\) vanishes identically. In particular every \(v\in B\) has a **distinct** partner \(v-2(v\cdot d)d\in B\), of equal coefficient magnitude. A direction perpendicular to \(d\) cannot occur in \(B\).

Choose a point on the wall with normal not perpendicular to \(d\), for example a supporting point in direction \(d\). Choose a real unit \(e\perp d\) such that all the distinct projections of \(B\) on \(d^\perp\) have distinct scalar products with \(e\). This excludes finitely many proper hyperplanes in \(d^\perp\). Use the affine complex plane \(Z=x_0+ye+td\) through this point, where \(x_0\perp e,d\) is the constant offset, with \(y,t\in\mathbb C\). In this slice the real wall contains a graph over an interval of \(y\). Restrict \(V,W\) to the slice. The real graph has a nontrivial subarc on an irreducible component \(Y\) of \(\{V=0\}\). Indeed \(V\) is not identically zero on the plane by its growth along the imaginary \(t\)-axis. The reduced plane zero curve has discrete singular and crossing points, with a single branch through every regular point. The closed irreducible complex curve \(Y\) carries \(W=0\) by the identity theorem.

On \(|\Im y|\le M\) the zeros of \(V\) obey \(|\Im t|\le C_M\). In either vertical direction one atom of the cosine grows like \(e^{k|\Im t|}/2\), its opposite decays, and the normalized \(H_0\) tends to zero by dominated convergence on the sphere. When \(|\Re Z|\to\infty\) in this bounded imaginary tube, \(H_0=o(1)\) uniformly. Thus all zeros approach the uniformly separated levels \(t=t_j=(\pi/2-\phi+j\pi)/k\), in complex distance. [Uniform estimates](traveling-atom-range.md)

Over any base disk \(|y|<R\) containing the initial arc projection, choose two vertical cuts in \(\Re t\) at cosine extrema far enough on either side of the arc. These cuts are free of zeros by the preceding estimates. The part of \(Y\) between the cuts over the disk is relatively closed and analytic and projects properly to the disk, since the \(t\) values are bounded. Its image is analytic by Remmert's theorem and contains a real interval, hence is the whole disk. Varying \(R\) gives a point of \(Y\) over every sufficiently large real \(y\). [Proper mapping theorem, Ch. II, Thm. 8.8](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf)

On the half-strip \(\Re y>R_0,\ |\Im y|<1\), Rouché's theorem gives precisely one simple root of \(V\) in each disk \(|t-t_j|<\epsilon\), for a fixed small \(\epsilon\) and all sufficiently large \(R_0\). The correction is small uniformly in \(j,y\) on the disk boundaries. A point of \(Y\) over a large real \(y\) belongs to one of these holomorphic root graphs. Its germ is that of \(Y\), and the whole graph lies on \(Y\) by analytic continuation on the half-strip. For real \(y\) its root is real by reality and uniqueness, and \(t(y)=t_j+o(1)\) along the ray.

Evaluating \(W=0\) there and using the real-axis decay of \(H_1\) gives
\[
 \sum_{v\in B}a_v e^{ikv\cdot(x_0+t_jd)} e^{iky(v\cdot e)}
             \longrightarrow 0 .
\]
A finite trigonometric sum tending to zero has all grouped coefficients zero, by averaging against each frequency. By the choice of \(e\) these groups are precisely the fibers of the projection onto \(d^\perp\). The \(x_0\) factor is constant in each group. Thus the atomic sum vanishes on the full real hyperplane \(x\cdot d=t_j\). Each fiber on the unit sphere has at most two points, giving the partner assertion.

If another incidence \(e'\) has a deficient column, take its entire real quadrature for \(W\). Its only atoms are \(e',-e'\), so their distinct partnership forces \(e'=\pm d\).

## The two opposite incidences cannot both be deficient

Use the normalized operator \(F=S-I\) with unitary \(S\). Put \(p=F\delta_d,\ q=F\delta_{-d}\). The reciprocity identity \(SJS=J\) gives \(q=-SJp,\ p=-SJq\). Dependence of each of the pairs \(p,Jp\) and \(q,Jq\) would make the span of \(p,q\) invariant under \(S\), whereas \(p,Fp,F^2p,\ldots\) are linearly independent by the [single-atom range theorem](traveling-atom-range.md). This proves the assertion. [Further consequences for opposite measurements](two-traveling-atoms.md)

Consequently, if a symmetry of the obstacle moves \(d\), the column at \(d\) has rank two. An isometry with a translation part multiplies the transformed column by a constant and a receiving phase \(e^{-ik\omega\cdot a}\), preserving dependence on its antipodal conjugate. In particular centrally symmetric obstacles have rank two for **every** real direction at **every** positive frequency. In a proper nested collision with positive wall clearance and connected outer obstacle, the stronger strict spectral count therefore applies to every direction except at most one for the fixed inner obstacle. [Strict spectral count and touching-wall extensions](nested-spectral-index.md)

Over **all positive frequencies** of the fixed obstacle, the set of real directions ever having rank one is at most countable. Indeed a nonzero entire quadrature vanishing on the wall restricts to a nonzero Dirichlet eigenfunction in every material component, by unique continuation. The wavenumbers therefore belong to a discrete set, and each contributes at most one direction. This statement concerns the measured radiation rank. It does not bound the directions at which two different obstacles might have the same column.
