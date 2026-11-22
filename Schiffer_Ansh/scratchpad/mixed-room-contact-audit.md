# Contact between choices in different one-wave scattering rooms

Fix one incident traveling plane wave, one positive wavenumber, dimension \(n\ge2\), and bounded \(C^2\) solids with connected exterior and a homogeneous soft or hard condition on each wall component. Take any common connected regular open exterior \(R\) containing the far seed, with all physical trials sharing its measured germ. The rooms are the components of \(\mathbb R^n\setminus\overline R\). We compare two **individually realized** solid components in different rooms, possibly drawn from different realizations. The following conclusions also hold at any open gap where the physical fields agree, without reference to rooms. [Compulsory source rooms and finite assembly](mixed-all-dimensional-source-rooms.md)

## 1. Independent verification of the roomwise construction

For \(p>n\) take \(F\in W^{2,p}_{\rm loc}\) lifting the common germ from \(R\) and agreeing with it outside a ball. Two extensions differ by a function \(h\) whose first jet vanishes on \(\partial R\). On any room \(G\) this gives \(L({\bf1}_G h)={\bf1}_G Lh\) for \(L=\Delta+k^2\), by the zero extension lemma applied to the value and each first derivative. Separately \(LF=0\) a.e. on \(\partial R\). Indeed use a globally extended actual field, for which this statement holds away from its measure-zero physical wall, then use locality of weak derivatives on zero level sets. This checks the often delicate possibility of a frontier of positive volume.

Set \(W_G=\mathcal G_k*({\bf1}_G LF)\) with \(L\mathcal G_k=-\delta\). A lifted change adds \(-{\bf1}_G h\) to \(W_G\), preserving its outgoing pattern \(q_G\) and its background \(F+W_G\) inside the room with its boundary jets. A finite change of realized room fillings preserves the exterior Helmholtz equation after the same zero-jet splice. The exterior of a finite union of positively separated filled candidate components is connected. Each physical component has a connected outer wall, and paths can be detoured around it along a thin connected exterior collar clear of the other components. Emptying rooms never creates contact. This verifies the local Neumann or Dirichlet exterior tests, the compulsory-room iff \(q_G\ne0\) criterion, and the simultaneous deletion conclusion in the linked note. Independence of the nonzero \(q_G\) follows by cutting a nonradiating linear combination of the associated \(W_G\) into its separate rooms using the same zero-jet formula. Every step uses finitely many changed rooms or the explicitly \(L^1\)-summable source decomposition.

## 2. Positive-height gaps are accessible

Suppose the selected closed solids meet at \(p\). At that point the outward normals are opposite since the solid interiors are disjoint. The contact belongs to \(\partial R\), since it is in the closures of two distinct complement rooms. In tangent coordinates the lower solid is below \(z=f_-(x)\) and the upper solid above \(z=f_+(x)\), where \(h=f_+-f_-\ge0\), \(h(0)=0\), and \(\nabla f_\pm(0)=0\). Work in a graph box with no other solid component of either realizing configuration present. Such a box exists because each configuration contains its own touching component and its other components have positive clearance from that component.

Every local positive-height component of the gap belongs to the common physical exterior component containing \(R\). For any \(x\) with \(h(x)>0\), take points of the two solid interiors a little below and above its two endpoints. The vertical segment connects two different components of the complement of \(\overline R\), so meets \(\overline R\). The meeting is between the endpoints or at one of them. Since \(h(x)>0\), nearby points of \(R\) are in the same local open gap, by exclusion of both solids and continuity of the graph heights. The gap over any connected positive-height horizontal set is connected and the fields therefore agree throughout it. Also \(h\) cannot vanish on a neighborhood of a contact, since \(R\) approaches every contact and is excluded by the solid interiors.

## 3. A soft wall excludes contact in all dimensions

Choose the lower wall to be soft when one is. Pick \(x_j\to0\) with \(h_j=h(x_j)>0\). On each fixed \(Mh_j\)-disk around \(x_j\), \(h/h_j\to1\) uniformly by the vanishing limiting slopes. Move the origin to the lower wall above \(x_j\), and divide all distances by \(h_j\). The two walls converge on compact sets to parallel planes at heights zero and one. The fixed soft-wall physical real phase, lifted harmonically by multiplication by \(e^{ks}\), admits uniform moving-center boundary doubling. After normalization and extraction it converges on the physical half-space to the restriction of a nonzero odd harmonic polynomial. The fixed-field doubling, Caccioppoli compactness, and polynomial-growth argument are detailed in the [soft cusp proof](cusp.md).

By section 2 the upper wall in each such compact patch is a physical soft or hard wall for the same lower field. Interior derivative convergence and convergence of upper normals give Dirichlet or Neumann data on the complete limiting plane at height one. The polynomial is accordingly odd or even about that plane by Cauchy uniqueness. Composition with the odd reflection at zero makes it periodic or antiperiodic in its normal coordinate. A periodic polynomial is independent of that coordinate and vanishes by oddness at zero. An antiperiodic polynomial vanishes as well. This contradiction leaves only hard/hard contacts.

Outside the room application, **opposite labels cannot have an exposed tangency of either orientation in any dimension**. For same-oriented tangent graphs the upper epigraph is locally connected and belongs to the joint physical exterior. If the graphs split arbitrarily near contact, select one fixed lower wall over a sequence of nonempty gaps; at scale equal to the height the whole rescaled compact patch is strictly ordered. If the lower wall is hard, its harmonic lift reflects evenly as a real Lipschitz elliptic equation. Interior doubling is uniform over centers in a fixed smaller ball by the local doubling theorem, so the moving-center normalization has the same nonzero polynomial-growth limit as above, now even on the lower plane. An odd and an even plane always yield the impossible antiperiodic polynomial, independent of which label is lower. If the graphs coincide locally, one field has two zero Cauchy traces on an open patch, also impossible. For opposite orientation use the exposed nonempty gap as before.

## 4. A hard contact is a compact invariant set

Assume both candidates are hard on their touching components. Let \(v\) be either real quadrature of the physical lower field, \(X\) its horizontal gradient on the lower chart and \(X_+\) its horizontal gradient at the upper endpoint of the gap. The corresponding vertical derivatives equal \(X\cdot\nabla f_-\) and \(X_+\cdot\nabla f_+\), respectively, by access and the two Neumann conditions. The true gradient has modulus \(C t(1+|\log t|)\) up to a \(C^2\) Neumann wall, as established by reflection and freezing the coefficient matrix in [the contact-flow proof, section 1](hard-seam-flow-uniqueness.md). Subtraction gives

\[
        |Xh|\le C h(1+|\log h|)
\]

at positive height. At zero height \(\nabla h=0\). Osgood uniqueness along the lower trace gradient flows makes the contact set invariant under both signs of each real quadrature gradient. Patching these local assertions and interchanging the two true configurations shows that the compact intersection of the two surfaces is invariant under both gradients on either surface.

The intersection has no relative wall interior by section 2. Thus no point of it can have a locally open joint orbit. In three dimensions independence of the two gradients at the contact already excludes it: the bound gives \(|\nabla h|\le C h(1+|\log h|)\) locally, and straight coordinate segments propagate zero height to an open neighborhood. For sufficiently smooth traces, full tangential Lie rank in any dimension also suffices by the orbit theorem. A nonempty intersection contains a critical point of the restriction to the entire wall of every real scalar quadrature. Indeed maximize the quadrature on the compact invariant intersection and flow in the positive gradient direction. If the intersection is finite, both wall gradients vanish at every point of it.

## 5. A quadratic hard pinch is impossible even at common critical points

Suppose the relative second fundamental form is positive definite, namely

\[
     h(x)=q(x)+o(|x|^2),\qquad q(x)=\sum_{i=1}^{n-1}\lambda_i x_i^2,\quad \lambda_i>0
\]

in orthogonal tangent coordinates. Choose a nonzero real quadrature \(v=\Re(\alpha U)\) with \(v(p)=0\). This quadrature cannot vanish identically by the prescribed traveling wave at infinity. The Neumann blowup of this fixed lower field at \(p\) admits a nonzero polynomial profile. Here are the details required with just a \(C^2\) wall. Use the orthogonal \(C^{1,1}\) flattening and even reflection from section 4 on the harmonic lift \(e^{ks}v\), leaving the lift variable \(s\) fixed. This yields a nonzero divergence-form solution with real Lipschitz elliptic matrix on a full ball, matrix equal to identity at \(p\) in orthonormal coordinates. Interior \(L^2\) doubling at \(p\) bounds all fixed rescalings after unit mass normalization; at this step even the fixed-center doubling theorem suffices. Interior divergence-form Schauder compactness gives \(C^1\) convergence on compacts after extraction, since the rescaled coefficients have uniformly bounded Lipschitz norms and local \(L^2\) controls local suprema. The limiting solution is an even harmonic polynomial by doubling growth. It is independent of \(s\) since the scaled factor is \(e^{krs}\). Undoing the flattening after rescaling changes coordinates and gradients by quantities converging in \(C^1\) to the identity on every compact. Write \(P(x,z)\) for the limit, \(p_0(x)=P(x,0)\). The limit is nonzero, \(p_0(0)=0\), and \(p_0\) cannot vanish identically because of evenness and harmonic Cauchy uniqueness. [Garofalo–Lin interior doubling](https://sites.math.washington.edu/~blwilson/Nodal/garafalolin86.pdf)

In the physical gap integrate the Helmholtz equation vertically. With \(\nabla_x\) denoting horizontal derivatives at fixed physical height, both moving-endpoint derivative terms cancel the boundary flux by the Neumann conditions:

\[
    \operatorname{div}_x\int_{f_-(x)}^{f_+(x)}\nabla_xv(x,z)\,dz
      =-k^2\int_{f_-(x)}^{f_+(x)}v(x,z)\,dz .
\]

The identity holds weakly throughout the chart. One may first integrate away from \(h=0\), then shrink a punctured disk to the isolated contact. Its lateral boundary term is \(O(\epsilon^{n-2}\epsilon^2)\) with the physical gradient bounded. Equivalently use the standard weak no-flux identity with a horizontal test. In coordinates rescaled by \(r\), divide the gap integrals by \(r\): the physical height after rescaling is \(h(rx)/r=rq(x)+o(r)\), and the PDE coefficient is \(r^2k^2\). The \(C^1\) convergence up to the lower boundary yields on every compact test set

\[
                         \operatorname{div}(q\nabla p_0)=0 .
\]

This equation has only constant polynomial solutions. Give monomials the orthogonal Fischer norm \(\|x^\alpha\|^2=\alpha!\prod_i\lambda_i^{-\alpha_i/2}\). Then \(q^*=\Delta_x\), while \(\nabla q\cdot\nabla=2\sum_i\lambda_i x_i\partial_i\) is diagonal with positive eigenvalue on each nonconstant monomial. Pair the equation with \(p_0\); its two terms are \(\|\Delta p_0\|^2\) and the nonnegative diagonal form. The latter is strictly positive for the nonconstant \(p_0\). This contradiction excludes the contact.

In particular independently realized choices with all hard components of positive definite outward second fundamental form assemble with arbitrary soft choices without a cross-room contact test. It is sufficient for each potential hard/hard contact to have positive definite relative curvature, allowing a weakly convex surface paired with a strongly convex one. This is a statement about roomwise recovery against specified fillings and does not assume a uniform curvature bound on the whole inverse problem.

### Higher-order pinches, especially in three dimensions

Suppose \(h(rx)=r^\ell(q(x)+o(1))\) locally uniformly as \(r\to0\), where \(q\) is homogeneous of degree \(\ell>1\), smooth and strictly positive on the tangent unit sphere. The same proof, dividing the rescaled integrals by \(r^{\ell-1}\), gives \(\operatorname{div}(q\nabla p_0)=0\). A nonzero homogeneous part \(p_m\) of degree \(m>0\) separately satisfies this equation by homogeneity. Write \(b=n-1\), \(p_m(r\theta)=r^m T(\theta)\). The spherical equation is

\[
       \operatorname{div}_S(q\nabla_S T)+m(m+b+\ell-2)qT=0.
\]

Take the sign such that \(T\) attains the positive value \(\|T\|_\infty\) at \(\theta_0\). Along every unit-speed great circle through \(\theta_0\) the restriction is a trigonometric polynomial of degree at most \(m\). Applying the trigonometric Bernstein inequality twice bounds each negative second derivative there by \(m^2\|T\|_\infty\). The spherical equation at that extremum and positivity of \(q(\theta_0)\) therefore impose

\[
                   \ell\le (b-2)(m-1).
\]

In physical **dimension three**, \(b=2\) and this contradicts every \(\ell>1\). Thus no hard/hard contact has a finite-order gap with strictly positive leading angular profile, irrespective of the order and of whether the Hessian vanishes. In \(n\ge4\) a positive-profile finite-order pinch whose order exceeds \((n-3)(M-1)\) is impossible when the true lower wall doubling bounds the profile degree by \(M\). This argument does not cover a leading polynomial that vanishes on the extremizing tangent directions. [Classical trigonometric Bernstein inequality and sharp extensions](https://people.tamu.edu/~terdelyi/papers-online/mathematika.pdf)

### Dimension three admits no isolated hard contact on a smooth lower wall

Here the lower wall is \(C^\infty\) near the contact, and the upper wall is arbitrary \(C^2\). No Taylor nondegeneracy is required of their difference. Suppose the contact is isolated. Use normal coordinates above the lower surface, with \(x\in\mathbb R^2\) smooth local coordinates orthonormal at zero, \(t\) the outward normal distance, and upper height \(h(x)>0\) for \(x\ne0\). Then \(h(0)=0,\ \nabla h(0)=0,\ h=O(|x|^2)\). Lower elliptic boundary regularity now gives a smooth one-sided field. Fixed-center Neumann doubling excludes infinite-order vanishing of the chosen nontrivial real quadrature \(v\) with \(v(0)=0\). Its first nonzero Taylor term in the full coordinates is a harmonic homogeneous polynomial \(P_m\), \(m>0\), even in \(t\) by the principal boundary equation. Its restriction \(p_m(x)=P_m(x,0)\) is nonzero, since zero trace plus evenness would give zero harmonic Cauchy data.

Write \(J(x,t)\) for the metric volume density, \(a^{ij}(x,t)=Jg^{ij}\) for the two tangential conductivity coefficients, and \(M^i=a^{ij}\partial_jv\). The metric has zero mixed normal entries. Multiplying the physical Helmholtz equation by horizontal tests and integrating out \(t\) gives

\[
  0=\frac1h\int_0^h \left(\sum_i\partial_i M^i+k^2 Jv\right)(x,t)\,dt
       +\frac{\nabla h}{h}\cdot M(x,h).
\]

The upper Neumann condition is exactly the cancellation of the endpoint flux for this identity. At \(|x|=r\), uniformly in \(0\le t\le h(x)=O(r^2)\), Taylor's theorem gives \(M(x,t)=\nabla p_m(x)+O(r^m)\) and \(\sum_i\partial_iM^i(x,t)+k^2Jv(x,t)=\Delta p_m(x)+O(r^{m-1})\); the formulas use only \(a(0,0)=I\). Put \(p_m(r,\theta)=r^m T(\theta)\). For every positive-gap point the exact equation has the form

\[
  0=m^2T+T''+O(r)
       +\frac{rh_r}{h}(mT+O(r))
       +\frac{h_\theta}{h}(T'+O(r)).
  \tag{1}
\]

Choose the sign with \(\max T=\|T\|_\infty=M>0\). At any such maximum the sharp trigonometric Bernstein bound yields \(m^2T+T''\ge0\). First suppose \(T\) is nonconstant. Choose a connected angular neighborhood \(I\) of a maximum defined by \(T>c\), where \(c<M\) is a sufficiently close positive regular value. Uniformly on \(\bar I\), \(-(m^2T+T'')/(mT)<1/2\). Both endpoints have \(T'\ne0\). Set

\[
                   A(r)=\min_{\theta\in I}\frac{h(r,\theta)}{T(\theta)-c}.
\]

For \(r>0\) small this positive minimum is attained inside \(I\). Locally away from \(r=0\) its minimizers stay in a common compact subset of \(I\), because strict positivity on the compact angular closure forces blowup of the quotient at the endpoints. Thus \(A\) is locally Lipschitz. At every differentiability radius the radial partial derivative at a minimizer gives \(rA'/A=rh_r/h\), by the one-variable difference-quotient comparison. There \(h_\theta/h=T'/(T-c)\). In (1) the angular numerator \(T'(T'+O(r))/(T-c)\) is nonnegative near both endpoints, uniformly for small \(r\), and at worst \(-O(r)\) on the remaining compact interior. The positive denominator \(mT+O(r)\) stays bounded away from zero. Consequently

\[
                          rA'(r)/A(r)\le 1
\]

at almost every sufficiently small radius. Integrating from \(r\) to a fixed \(r_0\) shows \(A(r)\ge A(r_0)r/r_0\), while evaluating at the fixed maximum angle gives \(A(r)\le Cr^2\). This contradiction rules out isolated contact. If \(T\) is a positive constant, take the ordinary angular minimum of \(h\) over the complete circle; its angular derivative is zero and (1) gives \(rA'/A=-m+O(r)\), an even stronger contradiction.

In particular there cannot be any contact of **disjoint-interior convex** hard candidates in three dimensions if at least one is strictly convex in the segment sense and at least one has smooth wall near the contact. Their supporting plane places both solids in opposite closed half-spaces, so the strictly convex one's supporting face is a singleton, yet no contact can be isolated. Either candidate may supply the smoothness. No lower curvature bound is necessary, and flat contacts of infinite order are included.

The same angular-minimum proof in tangential dimension \(b\ge3\) uses the entire near-maximum set \(\{T>c\}\) for a positive regular value \(c\) close to \(M\). On each tangent great circle the second derivative at a maximum is at least \(-m^2M\), giving \(rA'/A\le(b-2)(m-1)+\epsilon\) after shrinking that set. Therefore an isolated smooth-sided contact with \(h=O(r^\ell)\) requires \(\ell\le(n-3)(m-1)\), with no assumed angular limit for \(h/r^\ell\). In particular infinite-order isolated flat contacts are impossible in every dimension with one smooth side.

### One \(C^{2,\alpha}\) wall suffices for the isolated-contact theorem

Full smoothness in the previous argument is convenient but unnecessary. Assume one hard wall is \(C^{2,\alpha}\) for some \(\alpha>0\), and leave the other \(C^2\). The reflected harmonic lift \(u\) in the orthogonal flattening of section 5 solves \(\operatorname{div}(A\nabla u)=0\), with \(A\) Lipschitz and \(A(0)=I\). It has a unique nonzero leading homogeneous harmonic polynomial. A short argument establishes the asymptotics needed here. Start with \(u(0)=0\) and \(u=O(r^{1/2})\) by the local gradient bound. If \(u=O(r^s)\) for a positive half-integer \(s\), rescaled interior estimates give \(\nabla u=O(r^{s-1})\) on an annulus of radius \(r\). Hence \(F=(I-A)\nabla u=O(r^s)\), and \(\Delta u=\operatorname{div} F\). Localizing \(F\) by a cutoff equal to one near zero, write \(u\) near zero as a harmonic function plus its first Newtonian potential. The latter has a Taylor polynomial of degree \(\lfloor s+1\rfloor\) with remainder \(O(r^{s+1})\). Indeed its kernel is \(D\Gamma(x-y)\); on \(|y|\le 2r\) both the original term and its integrated Taylor terms cost \(O(r^{s+1})\). On \(|y|>2r\) Taylor's remainder of order \(\lfloor s+1\rfloor+1\) has the same bound by radial integration, since \(s+1\) is noninteger. The localized difference harmonic in the whole ball has its ordinary Taylor expansion. If the new polynomial is zero, increase \(s\) by one and repeat. Doubling forces termination. The first nonzero term \(P_m\) is homogeneous and harmonic by rescaling the original equation and the uniform interior gradient estimates. The lift and even reflection make it independent of the auxiliary variable and even in the lower normal. Undoing the orthogonal flattening, which has identity derivative at zero, preserves this leading polynomial.

In the original physical coordinates \(r^{-m}v(r\,\cdot)\) now converges to \(P_m\) in \(C^2\) up to the moving scaled lower wall in each fixed compact chart, using the ordinary uniform \(C^{2,\alpha}\) boundary Schauder bound for the homogeneous Neumann problem and compactness. This concerns derivatives of order at most two of the *rescaled* field, whatever the integer \(m\). One need not differentiate the actual lower wall \(m\) times.

Use Cartesian vertical graphs \(f_\pm\) with \(h=f_+-f_-\). The exact divided-flux equation now has the terms

\[
   \frac1h\int_{f_-}^{f_+}(\Delta_x v+k^2v)\,dz
   +\frac{\nabla h}{h}\cdot\nabla_xv(x,f_+)
   +\nabla f_-\cdot\frac1h\int_{f_-}^{f_+}\partial_z\nabla_xv\,dz=0.
\]

The last term is \(O(r^{m-1})\) since \(\nabla f_-=O(r)\). All heights in the integral are \(O(r^2)\) and the \(C^2\) convergence on the scaled unit annulus gives (1) with uniform \(o(1)\) errors instead of \(O(r)\). The angular minimum estimates use only convergence of those errors to zero. This proves the asserted extension to one \(C^{2,\alpha}\) surface. At two bare \(C^2\) walls the quadratic pinch theorem still applies, but the argument in this subsection would need a substitute for full \(C^2\) control of the rescaled solutions up to the wall.

### The \(C^2\) endpoint and the convex three-dimensional product

Both surfaces may in fact have just the original \(C^2\) regularity. We use no pointwise bound for second derivatives at either wall. In the full reflected coordinates above, scale the harmonic lift by \(u_r(\xi)=r^{-m}u(r\xi)\). The fixed-center Newton expansion just proved gives \(u_r=P_m+O(r^{1/2})\) in supremum norm on every fixed ball. The residual \(w_r=u_r-P_m\) solves

\[
  \operatorname{div}(A_r\nabla w_r)
       =-\operatorname{div}((A_r-I)\nabla P_m),\qquad
  \|A_r-I\|_\infty+\operatorname{Lip}(A_r)\le Cr .
\]

The displayed right side is bounded by \(Cr\) on each fixed ball. Interior \(W^{2,p}\) estimates on a smaller ball give \(\|w_r\|_{W^{2,p}}\le C_p r^{1/2}\) for any fixed \(p\) larger than the lifted dimension. Indeed in divergence form the uniformly Lipschitz coefficients permit interior difference quotients first, and the nondivergence equation then has bounded first-order coefficients, with the resulting lower-order gradient controlled by interpolation on nested balls. Freezing those coefficients as in section 4 gives

\[
 |\nabla w_r(X)-\nabla w_r(Y)|\le Cr^{1/2}\delta(1+|\log\delta|),
 \qquad \delta=|X-Y|<1/2,
\]

uniformly in a smaller fixed working ball. The bounded nondivergence forcing has norm \(O(r^{1/2})\), and the variable-coefficient Hessian term has a vanishing distance factor at the freezing point and \(L^p\) Hessian \(O(r^{1/2})\). The rescaled orthogonal flattening is \(C^{1,1}\), with derivative \(I+O(r)\) and derivative Lipschitz constant \(O(r)\). Therefore undoing it preserves the \(O(r^{1/2})\) logarithmic gradient modulus for the residual physical field after subtracting the *physical* polynomial \(P_m\). For the latter comparison use the smooth fixed polynomial and the \(O(r)\) Lipschitz perturbation of the derivative of the coordinate map. Restrict the lift to auxiliary coordinate zero.

Now subtract the two physical Neumann equalities at the endpoints of a single positive vertical column:

\[
  \nabla h\cdot\nabla_xv(x,f_+)
     =\partial_zv(x,f_+)-\partial_zv(x,f_-)
       -\nabla f_-\cdot(\nabla_xv(x,f_+)-\nabla_xv(x,f_-)).
\]

In the scaled coordinates the distance between endpoints is \(h/r\); divide the preceding difference by the physical height. The polynomial contribution has normal second derivative \(r^{m-2}[-m^2 T-T''+O(r)]\) by harmonicity and by the \(O(r^2)\) physical graph heights. The residual costs at most \(Cr^{m-2+1/2}(1+\log(r/h))\). Also \(\nabla f_-=O(r)\), and \(\nabla_xv(x,f_+)\) is \(r^{m-1}\big((mT+O(r^{1/2}))e_r+(T'+O(r^{1/2}))e_\theta\big)\). We obtain (1) with the errors in its coefficients \(O(r^{1/2})\) and the stand-alone error \(O(r^{1/2}(1+\log(r/h)))\).

At the minimizing angle of \(A=h/(T-c)\) write \(\log(r/h)=\log(r/A)-\log(T-c)\). The possibly unbounded positive part of \(-\log(T-c)\) near the two angular endpoints is absorbed by the positive term \(T'(T'+O(r^{1/2}))/(T-c)\), since \(T'\) stays bounded away from zero there. On the middle portion the logarithm is bounded. The angular minimum proof therefore gives at differentiability radii

\[
              rA'/A \le 1+Cr^{1/2}(1+|\log A|).
\]

Putting \(t=-\log r\), \(L(t)=-\log A(e^{-t})\), gives \(L'\le 1+Ce^{-t/2}(1+L)\) at large \(t\), since \(A\le Cr^2\). Gronwall first yields \(L=O(1+t)\), then direct integration gives \(L\le t+C\). This contradicts \(L\ge2t-C\).

The contradiction only needs \(h>0\) at all small radii in the chosen angular cap. Thus **every direction maximizing \(|T|\) belongs to the tangent cone of the contact set**, since any missing direction has a small contact-free angular neighborhood. Both directions of such a line maximize \(|T|\) by homogeneity and can use opposite projections of the same real phase if necessary. If \(T>0\) is constant, the angular cutoff has no useful derivative term. Instead follow the characteristic of the projected upper gradient in any missing cone, parameterized by radius. Its polar equation is \(d\theta/d\log r=O(r^{1/2})\), by the radial leading gradient \(mTr^{m-1}\). The total angular drift towards zero from a small fixed radius \(r_0\) is \(O(r_0^{1/2})\); starting centrally keeps it in that cone. The two divided Neumann equations along the path give
\(d\log h/d\log r\le-m+Cr^{1/2}(1+\log(r/h))\). The same Gronwall contradiction excludes even a single missing cone. This proves the antipodal tangent-cone assertion without an isolated-contact hypothesis. It also excludes infinite-order isolated flat contacts for two \(C^2\) walls in higher dimension by the near-maximum-set argument of the preceding subsection (a constant \(T\) may there use the full angular minimum).

Consequently **every pair of convex hard \(C^2\) room choices has automatic clearance in dimension three**. If two such solids touched, their convex intersection would lie in a common supporting plane. It has empty relative interior in that plane: a disk in the intersection makes an open portion of the two walls coincide with opposing interiors, so \(R\) cannot approach the relative interior of that disk. A compact convex subset of a plane with empty interior is a point or a line segment. At any relative endpoint its tangent cone has no antipodal line. This contradicts the preceding result. Together with the soft reflection argument, this gives a full individual-room product of arbitrary soft fillings and convex hard fillings in three dimensions. A true configuration or a candidate outside this selection does not need to be convex to define \(R\).

There are two further consequences. For compact analytic hard walls in three dimensions, any nonempty opposing contact set between the two room choices contains a cycle. This intersection is a compact subanalytic set of dimension at most one by the empty-interior test on the walls; it is thus a finite graph. An isolated vertex is excluded, and at a graph endpoint its single subanalytic half-arc has just one tangent ray, also excluded. A finite graph with no leaves and no isolated vertices contains a cycle. The conclusion does not require that the cycle itself be a globally smooth analytic circle.

For **arbitrary equal-far-field three-dimensional \(C^2\) hard obstacles**, even without rooms, no exposed common wall point can be an isolated intersection. A transverse intersection already has dimension one. At a same-sided tangency the two graph heights over a punctured disk have a fixed order if there are no other contacts. The lower graph's physical field exists throughout the gap and has the upper homogeneous Neumann trace by agreement obtained from the connected local epigraph above the upper graph. At an opposite-sided exposed tangency the nonempty strip over the punctured disk is connected and meets the common exterior. In both orientations the proof above excludes the supposed isolating neighborhood. In particular globally nested \(C^2\) hard bodies touching only on a finite nonempty set cannot have the same single incident field data, at any positive \(k\).

The same no-isolated-exposed-intersection conclusion in three dimensions follows for arbitrary **componentwise mixed** obstacles, by the preceding opposite-label exclusion and the soft/soft cusp theorem. The angular argument also gives two dimension-independent local hard/hard tests beyond curvature. If the leading tangential trace \(p_m\) is harmonic in the tangential variables, then \(\Delta p_m=0\) throughout and the near-positive-maximum argument gives \(rA'/A\le 1+Cr^{1/2}(1+|\log A|)\) in arbitrary tangent dimension, excluding isolated contacts. If \(m=2\), its Laplacian is constant. Choose the quadrature sign making that constant positive when it is nonzero; the quadratic form then has a positive maximum on the unit sphere. The same near-maximum test again excludes an isolated contact. Repeated maxima cause no issue for the isolated-contact conclusion since the entire near-maximum set is free away from zero and a positive regular level can be used; constant \(T\) uses the full spherical minimum. Thus an isolated contact in \(n\ge4\) must have a vanishing real quadrature of order at least three with nonharmonic tangential trace; in fact every available nonzero vanishing quadrature must have these features.

## 6. A physical obstruction to local proofs for higher-dimensional flat hard contacts

For \(n\ge4\) take the actual nontransparent axially illuminated hard ball. Its physical field depends only on axial coordinate \(s\) and transverse radius \(\rho\); the scattered field cannot vanish since the traveling incident wave does not have zero ball-normal derivative on the whole sphere. On a chart away from the axis each angular hypersurface in \(S^{n-2}\), extended along both \(s\) and \(\rho\), has purely angular normal, so is a local Neumann wall for the exact same physical total field. In an angular coordinate patch of dimension at least two take the opposing solids below \(\eta_1=0\) and above \(\eta_1=\eta_2^{2m}\) for any \(m\ge1\). Their arbitrarily thin positive gap and their tangent contact are compatible with every exact local Helmholtz jet, two physical quadratures and the genuine nonzero scattered far field. These local angular sheets do not close into compact bounded obstacles; they do not give a counterexample to roomwise assembly. In \(n=3\) the free traveling wave gives a simpler local model with \(z=0,z=y^{2m}\), extended in the propagation direction, but this model has zero scattering and supplies no bounded nonempty generator.

## 7. Unconditional product over data-defined groups of rooms

There is a coarser all-dimensional product needing no clearance check on the assembled choices. Join two rooms by an edge if their closures intersect. Group the rooms into connected components of this graph. Fix in each group its entire labeled filling from an individually realized configuration, and select only finitely many total solid components. Across different groups no two chosen closed solids can meet. Section 1 therefore realizes every such combination. An even simpler grouping uses the connected components of the known compact set \(\mathbb R^n\setminus R\). Distinct components are disjoint compact sets, and each closed room belongs to one component.

For the finest product over groups of the original rooms, join \(G,H\) exactly when some individually realized filling of \(G\) touches some individually realized filling of \(H\). The same proof applies to these groups. Every such edge must stay within one factor in *any* product partition of the rooms, since the two full configurations realizing the offending choices cannot be independently selected across factors. This characterizes the minimal forced grouping, although computing its edges can require the local inverse search. Sections 3–5 eliminate several pairs of fillings from the edge test without solving for a global competitor.

**What worked.** Combining two-sided physical flux with the normalized field eliminates a positive quadratic pinch even when all first-order orbit tests fail. The disjoint room interiors ensure access at each positive-height column. **Remaining case.** Degenerate relative curvature and compact, non-open joint gradient orbits can both occur locally. A proof of automatic all-geometry assembly still needs a global restriction on the hard components, or information about the first nonzero gap beyond its quadratic part.
