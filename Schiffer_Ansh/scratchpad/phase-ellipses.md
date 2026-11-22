# A single plane wave distinguishes planar ellipses

**Statement.** Suppose \(N=2\) and each candidate obstacle is the interior of one nondegenerate ellipse. Its center, orientation, and both semiaxes may vary. Circles are allowed. For each \(k>0\), each prescribed plane wave \(e^{ikx\cdot d}\), and either fixed sound-soft or fixed sound-hard boundary condition, equality of far fields implies equality of the two ellipses.

The proof has two geometric steps. Continuation of the measured exterior field recovers its unordered pair of foci. A finite angular expansion on a hypothetical confocal shell then rules out different sizes. The arguments below use standard direct exterior problem estimates, unique continuation, and the spectral theorem for a self-adjoint operator on a circle. No statistical assumption is involved. The paper of Lin and Hu studies singularities for **point sources** and sound-soft ellipses. It motivated checking focal singularities here. We derive the continuation and its nontriviality directly for a plane wave and both boundary conditions. [Lin and Hu, *Singularities of the analytical continuation of time-harmonic scattering by sound-soft ellipses*](https://my.nankai.edu.cn/_upload/article/files/b7/86/e529188948769fd00179fc2a96be/5662b29d-9cee-4215-8db2-9460a16dcb16.pdf)

## Experiment 3. Does the exterior field continue on the full two-sheeted surface?

Take a noncircular ellipse in a rigidly aligned frame, with center the origin and foci \(\pm f\), \(f>0\). Write the plane coordinate as \(z=x+iy\). On the cylinder \((\mu,\theta)\in\mathbb R\times(\mathbb R/2\pi\mathbb Z)\), set

\[
 z=f\cosh(\mu+i\theta),\qquad q=k^2 f^2/4.
\]

The elliptical boundary is \(\mu=\mu_0>0\) on the physical sheet. The Euclidean metric factor \(h\) satisfies \(h^2=f^2(\cosh 2\mu-\cos 2\theta)/2\). On the ellipse \(ds=h\,d\theta\), and \(\partial_\nu=h^{-1}\partial_\mu\) for the normal pointing toward increasing \(\mu\). The pulled-back Helmholtz equation is

\[
 U_{\mu\mu}+2q\cosh(2\mu) U-AU=0,\qquad
 A=-\partial_\theta^2+2q\cos(2\theta).
\]

Let \(A\phi_j=\lambda_j\phi_j\) in an orthonormal real periodic basis. Boundedness of the angular potential and the min–max principle give \(\lambda_j\asymp j^2\) for large \(j\). Standard differentiation of the angular ODE and Sobolev embedding bound each fixed \(C^\ell\) norm of \(\phi_j\) by a polynomial in \(1+|\lambda_j|\).

**Angular coefficients of plane-wave data.** On the boundary, the prescribed scattered-field datum \(g=-u^i\) in the Dirichlet case or \(g=-\partial_\mu u^i\) in the Neumann case is entire and periodic in complex \(\theta\). Indeed \(x=f\cosh\mu_0\cos\theta\) and \(y=f\sinh\mu_0\sin\theta\). Rigid translation and rotation of the ellipse preserve this property. For every \(b>0\) we claim

\[
 |(g,\phi_j)|\le C_b e^{-b\sqrt{\lambda_j}}\quad(\lambda_j\ge1).
\]

For a strip of width \(w\), let \(\|g\|_w\) denote its supremum there and put \(V_w=\sup_{|\operatorname{Im}\theta|\le w}|2q\cos2\theta|\). When applying \(A\) successively \(p\) times, shrink the strip by \(w/p\) at each application. Cauchy's estimate for the second derivative gives

\[
 \|A^p g\|_0\le (2p^2/w^2+V_w)^p\|g\|_w.
\]

Taking the inner product against \(\phi_j\) and integrating by parts \(p\) times bounds the coefficient by \(\sqrt{2\pi}\|g\|_w[(2p^2/w^2+V_w)/\lambda_j]^p\). For \(p=\lfloor w\sqrt{\lambda_j}/4\rfloor\) the ratio is at most \(1/2\) once \(j\) is large for this fixed \(w\). The arbitrary strip width gives the claim.

**Outgoing solutions do not spoil this decay.** In these coordinates the map from a trace of the outgoing solution to its other Cauchy trace, using \(w_\mu\) for the derivative, acts diagonally on the \(\phi_j\). Here is a justification that also covers a repeated angular eigenvalue. Orthogonally project an exterior field \(w(\mu,\cdot)\) onto the span of any one \(\phi_j\) at each \(\mu\). The projection solves the same PDE and is outgoing. To check the last assertion set \(s=fe^\mu/2\). Uniformly in \(\theta\), \(x=s(\cos\theta,\sin\theta)+O(s^{-1})\), and \(\partial_s x=(\cos\theta,\sin\theta)+O(s^{-2})\). The outgoing field has \(w=O(s^{-1/2})\), \(\nabla w=ik\widehat x\,w+O(s^{-3/2})\), and hence \((\partial_s-ik)w=O(s^{-3/2})\). Projection commutes with \(\partial_s\). For the projected product \(a(s)\phi_j(\theta)\) the physical radial derivative differs from \(\partial_s\) by \(O(s^{-2})\partial_s+O(s^{-3})\partial_\theta\), preserving the Sommerfeld condition. Consequently uniqueness of the homogeneous exterior problem removes every component projected from data in a different mode.

The diagonal multipliers for outgoing boundary data grow at most polynomially in \(1+|\lambda_j|\). In the Dirichlet case apply the bounded exterior Dirichlet-to-Neumann map \(H^{1/2}\to H^{-1/2}\) to boundary input \(\phi_j\). Pair its output with \(\phi_j\) using \(ds\). Since \(\|\phi_j\|_{L^2(d\theta)}=1\) and \(ds=h\,d\theta\), this pairing is the multiplier taking \(w\) to \(w_\mu\) in the mode. It is bounded by \(C\|\phi_j\|_{H^{1/2}(\partial D)}^2\). The angular ODE gives a polynomial bound. In the Neumann case apply the bounded exterior Neumann-to-Dirichlet map \(H^{-1/2}\to H^{1/2}\) to physical boundary data \(\phi_j/h\), then pair its output with \(\phi_j/h\) using \(ds\). This bounds the multiplier taking \(w_\mu\) to \(w\) by \(C\|\phi_j/h\|_{H^{-1/2}(\partial D)}^2\). The metric factor on the physical ellipse is smooth and strictly positive. Both exterior maps exist at all positive real \(k\).

Thus both Cauchy traces of the outgoing scattered field at \(\mu_0\) have coefficients decreasing faster than \(e^{-b\sqrt{\lambda_j}}\) for every \(b\). Denote the radial coefficients by \(a_j(\mu)\). The ODE

\[
 a_j''=(\lambda_j-2q\cosh(2\mu))a_j
\]

has a global solution for those data. On any compact interval \(I\) containing \(\mu_0\), Grönwall applied to the pair \((a_j,a'_j/\sqrt{\lambda_j})\) bounds its amplification by \(e^{C_I\sqrt{\lambda_j}}\) when \(\lambda_j\ge1\). Higher derivatives cost only polynomial factors on \(I\). The two-sided rapid exponential decay dominates these costs. It follows that \(\sum_j a_j(\mu)\phi_j(\theta)\) and all fixed derivatives converge uniformly on each such interval. The finitely many modes with \(\lambda_j<1\) pose no issue. The sum agrees with the original scattered field on the physical exterior by the radial Cauchy equations. Adding the pulled-back plane wave gives a smooth global total field \(U\) on the cylinder. It is real analytic there by analytic elliptic regularity applied to the displayed cylinder PDE, including at the two branch points where its principal part is still the usual two-dimensional Laplacian.

**What worked.** The incident datum extends to strips of arbitrary width. That gives enough angular decay to propagate through every fixed negative \(\mu\), even though continuation of general merely smooth boundary data is ill posed.

**Where it stops.** A nonelliptical boundary generally mixes angular modes. Smoothness of its exterior Dirichlet-to-Neumann map alone only provides bounds in ordinary Sobolev norms. The multiplication-by-mode argument relies on separation at the boundary.

## Experiment 4. Does continuation force both foci to be detectable?

Away from \(\pm f\), the cylinder above is a two-sheeted cover of the plane with deck transformation

\[
 \sigma(\mu,\theta)=(-\mu,-\theta).
\]

Indeed the substitution \(t=e^{\mu+i\theta}\) gives \(z=(f/2)(t+t^{-1})\). Its two roots are exchanged upon going once around either simple discriminant zero \(z=\pm f\). The corresponding continued germs of the total field are the values of \(U\) on the two sheets.

The two germs cannot coincide on an open patch. If they did, analytic continuation on the connected cylinder would give \(U=U\circ\sigma\) everywhere. The field would descend to a single-valued Helmholtz solution off the two foci. It is bounded near each focus because the two coordinate preimages there merge at a regular finite cylinder point and \(U\) is smooth. A bounded solution of the two-dimensional Helmholtz equation at an isolated puncture extends across it. For example, Fourier–Bessel expansion on a punctured disk shows that the logarithmic order-zero and singular higher-order solutions all have zero coefficients. Subtracting the incident wave would then give an entire outgoing scattered field, which vanishes by the free-space radiation uniqueness theorem. The plane wave itself cannot meet the prescribed boundary condition. Its trace has modulus one, and for Neumann its normal derivative \(ik(d\cdot\nu)e^{ikx\cdot d}\) is nonzero at a supporting point with normal \(d\). This contradiction proves that circling either focus changes the germ.

Now suppose two noncircular ellipses have equal data. Rellich's lemma gives identical exterior germs at a point outside a large ball containing both. If \(p\) is a focus of only the first ellipse, continue this germ along a path to a small loop around \(p\), then return along the reverse path. Avoid all four possible foci. For the first geometry the loop exchanges sheets. For the second it acts trivially. Uniqueness of continuation of real-analytic germs along a fixed path contradicts the preceding paragraph. Thus the unordered focal pairs coincide. The two axes and center are now known from the foci.

**What worked.** Boundedness on the two-sheeted cover converts any hypothetical cancellation of monodromy into removability and an impossible entire outgoing field. Both foci are detectable even when the incidence is parallel to a symmetry axis.

**Where it stops.** The argument fixes the focal distance and position, leaving all confocal ellipses as possible candidates. The next experiment distinguishes them.

## Experiment 5. Can a confocal shell conceal its size?

Suppose \(\mu_1>\mu_0>0\) give two different confocal ellipses with identical data. The total field exterior to the smaller one satisfies the homogeneous boundary condition on both ellipses. The inner boundary condition comes from its direct problem, and the outer one follows by matching exterior fields and derivatives there. Each angular coefficient on the intervening shell satisfies the radial ODE above with two zero endpoint values or two zero endpoint derivatives. Integration by parts gives

\[
 0=\int_{\mu_0}^{\mu_1}
 \bigl(|a'_j|^2+(\lambda_j-2q\cosh(2\mu))|a_j|^2\bigr)\,d\mu .
\]

Every \(\lambda_j>2q\cosh(2\mu_1)\) therefore has \(a_j=0\). The radial ODE propagates this zero throughout the exterior. The total field on every large confocal ellipse belongs to the same finite-dimensional angular space \(V\). The scattered field there tends uniformly to zero. However, the incident plane waves on these coordinate curves have constant \(L^2(d\theta)\) norm \(\sqrt{2\pi}\) and tend weakly to zero as \(\mu\to+\infty\). To check weak convergence, the phase is \(k s\cos(\theta-\alpha)+O(s^{-1})\), where \(d=(\cos\alpha,\sin\alpha)\) and \(s=fe^\mu/2\). For any smooth angular test function the leading oscillatory integral tends to zero by integration by parts away from the two stationary points and then shrinking neighborhoods of those points. Density gives weak convergence in \(L^2\). Projection onto \(V\) therefore tends to zero in norm. The incident traces stay a positive distance from \(V\), contradicting the decaying scattered correction. The two boundaries agree.

**What worked.** The radial energy identity uses a strict high-mode cutoff at every frequency \(k\), including shell eigenfrequencies. The obstruction comes from the full angular dependence of the incident wave at infinity.

**Where it stops.** General shells possess no separated radial ODE. Interior eigenvalue multiplicity by itself cannot yield this finite angular space.

## Experiment 6. Which conclusions survive for an arbitrary competing obstacle?

Let a noncircular ellipse and any planar \(C^2\) obstacle \(D\) with connected exterior produce the same data. The two foci of the ellipse must belong to the closure of **one connected component of \(D\)**.

First suppose a focus lies in the connected exterior of \(D\). From the common exterior germ at infinity take a path there to a small loop around the focus. Keep the path and loop off both foci and inside the exterior of \(D\). Analytic continuation of the field for \(D\) around that loop has trivial monodromy. The elliptical field undergoes sheet exchange, giving a contradiction. Both foci therefore belong to \(\overline D\). If the foci lie in distinct components of \(\overline D\), enclose just one such component by an exterior loop. For completeness, a compact \(C^2\) planar boundary is a finite union of disjoint smooth Jordan curves. Connectedness of the exterior excludes interior holes. Distinct obstacle components are positively separated, and pushing the Jordan boundary of either component slightly along its outward normal yields a simple exterior loop surrounding just that component. Connect it to the exterior base point as before. Its winding number is one around exactly one focus, again giving a contradiction.

**What worked.** The argument only needs single-valued continuation of the competitor in its ordinary connected exterior. Its shape and number of components can otherwise vary.

**Where it stops.** A smooth component can contain both foci and still have arbitrary shape. The loop test alone supplies no scale or shape information beyond this enclosure.

### Circular cases

Polar log coordinates \(z=z_0+e^{\mu+i\theta}\) give the same continuation proof with \(A=-\partial_\theta^2\) and radial potential \(k^2e^{2\mu}\). Here the cylinder maps bijectively to the punctured plane, so continuation is single-valued away from the center. The center is a genuine nonremovable singularity, since otherwise the scattered field would be entire and outgoing. For two circles with different centers, continuation on the complement of both centers makes the singularity of either one removable using the other field. Concentric circles with different radii are excluded exactly as in Experiment 5 with this polar angular operator and radial potential. A circle and a noncircular ellipse cannot give equal data, since the circle has trivial monodromy around any loop avoiding its center while the ellipse has nontrivial monodromy around either focus. The circular result agrees with existing one-wave ball literature. [Liu, 1997](https://doi.org/10.1088/0266-5611/13/4/011)

### Scope

The theorem compares two individual planar ellipses. An arbitrary competing smooth shape or even a union of ellipses need not have the continuation surface used in Experiment 3. Extending the argument there would require separate control of the continuation or another method.
