# Two prescribed incidences always give at least three real radiation signatures

Fix an arbitrary nonempty admissible bounded \(C^2\) sound-soft obstacle in \(\mathbb R^n,\ n\ge2\), \(k>0\), and **any two distinct** real incidence directions \(d_1,d_2\), including opposites. With \(A_1,A_2\) their far fields, and \(Jf(\omega)=\overline{f(-\omega)}\), one has
\[
          \dim_{\mathbb C}\operatorname{span}\{A_1,A_2,JA_1,JA_2\}\ge3 .
\]
This is the real rank \(g\) in the [strict spectral count](nested-spectral-index.md). Indeed the real projections of \(c_1 A_1+c_2 A_2\) under \((I+J)/2\) span a real form of the displayed space, and scaling all columns by the same nonzero constant preserves the rank. If the obstacle and a strictly larger connected sound-soft obstacle have coincident columns for these two prescribed directions, their Dirichlet counts necessarily obey
\[
           N_<(D)\ \ge\ N_\le(K)+N_<(D\setminus\bar K)+3
                      \ \ge\ N_\le(K)+4 .
\]
Here \(K\Subset D\) and all counts use the measured energy \(k^2\). The last inequality uses the nonzero shell eigenspace with at least two independent real quadratures from even the first traveling wave, forcing some shell eigenvalue below \(k^2\) (on a component where both are independent, by unique continuation). The rank statement itself has no nesting or spectral assumptions.

The same conclusion holds if the proposed class merely requires proper inclusion \(K\subset D\) with connected outer solid \(D\). At a point of contact, nesting gives a common tangent with the same exterior side, and the locally common exterior is exposed by the connected exterior of \(D\). Equal columns would then force equality of the whole contacting boundary components by the Dirichlet contact theorem. The connected bounded \(D\) with connected exterior has only one boundary component, by separation for compact embedded hypersurfaces. The inner material component with this same outer wall has no cavity, since the exterior of \(K\) is connected. It would already fill \(D\), contradicting proper inclusion. Thus any properly nested equal-column pair has positive wall clearance. [Contact proof and propagation around a component](../Schiffer_Ansh/scratchpad/contact-audit.md)

## A finite set of complex phases cannot support a common wall

For nonparallel \(d_1,d_2\) use the affine plane through a transverse wall point parallel to their span. Write \(Z=x_0+td_1+ye\), where \(x_0\perp d_1,d_2\), \(e\perp d_1\) is unit in the plane, \(c=d_1\cdot d_2\), \(s=e\cdot d_2\ne0\). A support point in direction \(d_1\) supplies a real wall arc projecting onto a real interval of \(y\).

Write \(E(z)=((z+z^{-1})/2,(z-z^{-1})/(2i))^T\), \(\xi=e^{ikt}\), \(\eta=e^{ik(ct+sy)}\). Suppose two entire real quadratures vanish on the wall and in this plane have leading vector
\[
                 E(\xi)+T E(\eta)
\]
up to a vector of Herglotz fields with analytic densities, with \(T\) a real \(2\times2\) matrix. If \(T^TT\ne I\), the zero set of this leading vector in \((\mathbb C^*)^2\) is finite, possibly empty. Indeed \(E(z)^TE(z)=1\), so any root has \(E(\eta)^T(T^TT-I)E(\eta)=0\). This nonzero Laurent polynomial has finitely many roots. It is nonzero because its values on the real unit circle range over the quadratic form on all real unit vectors. Then \(E(\xi)=-TE(\eta)\) fixes \(\xi\).

Let \(X\) be the joint complex zero set including the corrections. One irreducible curve \(Y\) of \(X\) carries a real wall subarc. On \(|\Im y|\le M\) the first quadrature bounds \(|\Im t|\) at its zeros. Its growing cosine atom in direction \(\pm d_1\) dominates all \(\pm d_2\) terms because \(|c|<1\), and dominates the normalized integral by dominated convergence. Thus on this tube \(\xi,\eta\) lie in a compact subset of \((\mathbb C^*)^2\) at joint zeros. As \(|\Re Z|\to\infty\) both integral corrections tend uniformly to zero. Consequently the phase pairs at those zeros approach the finite root set just found. If that set is empty, no joint zeros escape in the tube and proper projection gives a contradiction immediately, as in the [single-atom proof](traveling-atom-range.md).

Otherwise choose \(\alpha\) such that the line \(k\Re t=\alpha\pmod {2\pi}\) avoids the arguments of every possible limiting \(\xi\). At large real spatial distance all these cuts are free of joint zeros in \(|\Im y|\le M\), uniformly over the cuts. Over each disk \(|y|<R\) containing the wall germ, enclose the germ between two distant cuts. This cropped curve is relatively closed and projects properly since \(|\Im t|\) is bounded. Its analytic image contains an interval, hence is the entire disk. Thus \(Y\) meets the region of arbitrarily large real \(y\). [Details of the projection argument](unique-deficient-direction.md)

Use now the half-strip \(\Re y>R_0,\ |\Im y|<1\). For \(R_0\) large **every** cut there is free of joint zeros because the real spatial distance is at least \(\Re y\). Enclose one far point of \(Y\) between two fixed cuts. The cropped curve projects properly to the half-strip, and its projection is nonconstant on every germ of \(Y\), since \(Y\) is irreducible and the initial arc projects nonconstantly. Its image is therefore the whole connected half-strip. For every real \(y>R_0\) there must be a joint zero with \(t\) between those same fixed cuts. As \(y\to\infty\), such \(t\)'s tend in distance to a finite set, because \(\xi\) tends to a finite set and both parts of \(t\) are bounded. So \(\eta e^{-ikct}=e^{iksy}\) must tend in distance to a finite set. This contradicts \(s\ne0\). This proves the claimed wall obstruction.

## Applying the obstruction to the actual columns

For two nonparallel directions the [one exceptional direction theorem](unique-deficient-direction.md) makes at least one individual radiation map have real rank two. Relabel it as the second one. Suppose that the joint rank were two. The full real coefficient-to-radiation map on \(\mathbb R^2\oplus\mathbb R^2\) then has two-dimensional kernel, projecting isomorphically to the first coefficient plane. Take its basis with the first coefficients giving the cosine and sine for \(d_1\). These two deficient combinations extend to entire real fields vanishing on the wall, with leading vector exactly \(E(\xi)+TE(\eta)\) for some real \(T\), by linearity of the [entire-quadrature construction](algebraic-quadrature.md).

The finite-phase argument forces \(T\) orthogonal. Every orthogonal matrix in dimension two sends \((\cos t,\sin t)\), viewed as a complex number, to \(e^{i\alpha}e^{\pm it}\). Form the complex combination of the first entire field plus \(i\) times the second. Its incidence has just two nonantipodal atoms, at \(d_1,\pm d_2\), and an analytic Herglotz correction. Such an entire field cannot vanish on the whole wall by the [two-atom theorem in all dimensions](two-traveling-atoms.md). This excludes joint rank two.

For opposite directions let \(p=F\delta_d,\ q=F\delta_{-d}\) in unitary normalization. They are linearly independent since a transparent combination of the two incident waves alone would force a bounded smooth wall into a discrete union of parallel planes. Joint rank two would make their span \(J\)-invariant. The identities \(SJp=-q,\ SJq=-p\) would make it \(S\)-invariant as well, contradicting the [infinite independent iterates](traveling-atom-range.md) of \(p\). This completes the bound for all distinct directions.

The bound constrains a two-measurement collision and leaves open whether the two scattering columns themselves can agree for an arbitrary pair.
