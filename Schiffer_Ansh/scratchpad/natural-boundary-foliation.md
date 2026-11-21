# A physical accessibility criterion at a natural boundary of the exterior conformal map

Consider a fixed planar analytic sound-hard Jordan obstacle \(D\), with normalized exterior conformal map \(f(t)=at+a_0+O(1/t)\), \(a>0\), regular through the unit circle. Assume the following about its continuation.

* It is single-valued and holomorphic for \(|t|>r\), \(0<r<1\), and the entire circle \(|t|=r\) is a natural boundary, in the sense that \(f\) admits no holomorphic extension through any open arc.
* \(f'\) is bounded on \(r<|t|\le1\). This gives a continuous extension of \(f\) to the inner circle. No lower bound on \(f'\), regularity of the inner image, or univalence below the true wall is required.

**Theorem.** There is \(k_D>0\) such that a single prescribed plane wave at each \(0<k<k_D\) identifies this obstacle among all admissible planar \(C^2\) sound-hard rivals. The threshold is uniform in the incident direction. The proof uses boundedness of the field through the entire parameter annulus, and a holomorphic differential equation which forbids an inverse path from escaping at an inner point whose physical image lies in the rival's exterior.

## Experiment 1. Follow the complexified Neumann condition

Suppose \(D'\subsetneq D\) is a hypothetical equal-data rival. A touching nested rival is already excluded by the contact theorem; hence \(\partial D\) lies in the open exterior \(E'\) of the rival. Put \(f^*(s)=\overline{f(\bar s)}\), \(h(t)=f^*(1/t)\). Throughout \(r\le|t|<1\), \(h\) is holomorphic and \(h'\ne0\), since \(1/|t|>1\) lies in the exterior conformal region.

The physical total field \(u'\) of the rival has a holomorphic complexification \(V(z,w)\) near \((z,\bar z)\) at any \(z\in E'\), and it continues along any path whose two coordinates lie independently in \(E'\) and its conjugate. This last statement permits branches. To verify it, use the outgoing boundary representation of the scattered field as a double layer with density equal up to sign to its physical total/scattered trace, and, if using the scattered representation, the single layer with its physical normal derivative. The exact combination is immaterial. Each kernel is formed from the outgoing fundamental solution as a function of \((z-y)(w-\bar y)\). Near every nonzero argument its Hankel function is holomorphic on a local branch, as are its source derivatives. Against a compact boundary and a compact continuation path, the two factors stay uniformly separated from zero. A finite covering by small polydisks continues the kernels under the integrals; equivalently, after initial choices one can continue the logarithms of the two factors separately along those coordinate paths. The incident plane wave is entire in \(z,w\). The initial branch agrees with the physical field at the starting point.

On \(|t|=1\), where \((f(t),h(t))\) is the actual pair \((z,\bar z)\), the zero radial derivative of \(u'\) on the true wall gives

\[
 f'(t)V_z(f(t),h(t))-h'(t)V_w(f(t),h(t))=0.
 \tag{1}
\]

It follows by one-variable holomorphic continuation that (1) holds on that branch along any parameter path inside the unit circle for which \(f(t)\in E'\). Indeed \(\overline{h(t)}=f(1/\bar t)\) automatically lies in the actual true exterior, hence in \(E'\).

Suppose such a path ends at \(t_0\) on the inner circle, with \(p=f(t_0)\in E'\). On an inner-annulus half-neighborhood of \(t_0\), \(f(t)\) is close to \(p\) by continuity. There one branch of \(V\) is holomorphic on a bidisk around \((p,h(t_0))\) and obeys (1); choose the branch from the final portion of the path and apply the identity theorem. The image of this half-neighborhood is a graph in the \(w=h(t)\) variable solving the holomorphic differential equation

\[
 \omega=V_z\,dz-V_w\,dw=0.
\]

The two coefficients cannot both vanish identically in the bidisk. Otherwise this branch of \(V\) is constant, and continuation back to its starting germ contradicts the plane-wave asymptotic. Divide their greatest common local holomorphic factor. The reduced one-form has an isolated singular set in a sufficiently small bidisk, since coprime holomorphic germs in two variables cannot have a common curve of zeros. This division preserves (1) on the graph unless the graph lies in the common zero divisor. In the latter case it already satisfies a nontrivial analytic curve equation and the same analytic-curve argument in the next paragraph applies, by taking a local reduced component and avoiding isolated singularities and vertical tangencies. Alternatively that case everywhere on an open part of the original graph would continue the simultaneous vanishing of both derivatives back to a true-wall arc. A phase rotation of its constant trace gives zero real Cauchy data for a nontrivial real phase component there, which is impossible for a plane wave plus a radiating field.

Since \(h\) is locally injective, a continuum of distinct endpoint parameters gives a continuum of distinct \((f(t),h(t))\). On a smaller endpoint arc choose a graph point away from the isolated singular set. A nonsingular holomorphic one-form in two variables has local holomorphic leaf coordinates (straighten a nonvanishing dual holomorphic vector field). The connected nearby graph and its continuous inner edge lie in a single analytic leaf. Projection of this leaf to \(w\) is nonconstant, since its edge contains an arc of distinct \(h(t)\). Its branch points are thus isolated. At an edge point avoiding them, the implicit function theorem writes \(z\) analytically in \(w\), extending \(f(t)\) across that point. This contradicts the full natural boundary.

**What worked.** A finite accessible end inside an actual rival exterior forces local analytic continuation of the *geometry*, at some point of every sufficiently short edge arc. This argument is independent of \(k\), requires no estimates of the rival field, and works at a constant-frequency resonance.

**Where it stops.** A chart can have one isolated singular direction on its convergence circle and extend across all the other arcs. For that chart it is consistent to find a continuable point next to the escaping lift. Unbounded or discontinuous chart limits also defeat the finite bidisk argument.

## Experiment 2. Bound the field on the whole annulus in characteristic coordinates

Translate and phase-normalize the incident wave so that \(a_0=0\). Let \(s=\log|t|\), \(A=-\log r\), \(X(s,\theta)=2a\cosh s\cos(\theta-\alpha)\), \(U=u_D\circ f\) on the physical side, and \(W=U-1-ikX\). On any fixed physical collar \(0\le s\le L\),

\[
 \sup(|W|+|W_\theta|)\le C_L\eta_k,\qquad
 \eta_k=k^2(1+|\log k|)^2.
\]

The function bound follows from the fixed-shape small-frequency layer expansion. Smooth-boundary Neumann estimates on a slightly larger collar then give the first derivative bound: the equation has coefficient smooth on the fixed collar and forcing \(O(k^2)\) in smooth norms, and \(W_s(0)=0\). For each strictly smaller strip \(-T\le s\le0\), \(T<A\), the analytic continuation of \(U\) already follows from the verified compact-cylinder argument in [critical-wall-extrema.md](critical-wall-extrema.md). Its constants may deteriorate as \(T\uparrow A\); here we need a uniform estimate.

Fix a real angle \(\theta\). Complexify the angular variable as \(\theta+i\eta\). Then \(H(s,\eta)=W(s,\theta+i\eta)\) satisfies

\[
 H_{ss}-H_{\eta\eta}+k^2 K H
  =-k^2 K(1+ik X(s,\theta+i\eta)),
\quad
 K=(tf'(t))\vert_{t=e^{s-\eta+i\theta}}\,
   (vf^{*\,\prime}(v))\vert_{v=e^{s+\eta-i\theta}} .
 \tag{2}
\]

For the initial, positive-side triangle \(s\ge0,\ s+|\eta|\le T\), the two log-radii \(s\pm\eta\) lie in \([-T,T]\), hence \(K,X\) are bounded by a fixed constant independent of \(T<A\), thanks to the bounded derivative at the inner end. Reflect \(H,K,X\) evenly across \(s=0\), using the zero normal derivative of \(H\) there. The reflected solution is a weak solution of (2). Use \(\eta\) as wave time, with diagonal data \(H(s,0)=W(s,\theta)\), \(H_\eta(s,0)=iW_\theta(s,\theta)\) and their even reflections. The one-dimensional d'Alembert representation gives

\[
 \sup_{|s|+|\eta|\le T}|H(s,\eta)|
 \le C_A\eta_k+
 C_A k^2 \big(1+\sup_{|s|+|\eta|\le T}|H(s,\eta)|\big).
\]

To justify applying (2) on this entire triangle for \(T<A\), in the compact-cylinder argument choose a physical angular weight \(w(s)=B-\beta |s|\) with \(T<B<A,\ \beta<1\) and sufficiently large fixed physical collar. Then \(w(s)>T-s\) on the required positive triangle; the holomorphic Fourier sums agree with \(H\). Reflection need not be analytically smooth in \(s\) to use the wave integral. For small \(k\), absorb the last term to obtain \(|H(0,\eta)|\le C_A\eta_k\) on \(|\eta|\le T\), with \(C_A\) independent of \(T\).

Next use \(-s\) as wave time on the inward triangle \(-T\le s\le0,\ |\eta|\le T+s\), with the original, unreflected coefficient \(K\). The initial displacement on \(s=0\) was just bounded, and the initial velocity vanishes exactly. Again both log-radii lie in \([-T,T]\). The same d'Alembert inequality and absorption give \(\sup|H|\le C_A\eta_k\) on this triangle. The holomorphic sums from the compact-cylinder construction justify the formula on each strict triangle here as well. Letting \(T\uparrow A\) yields the uniform estimate

\[
 \sup_{-A<s\le0,\,\theta\in S^1}|U(s,\theta)-1-ikX(s,\theta)|\le C_A\eta_k .
 \tag{3}
\]

In particular \(\Re U\ge1/2\) everywhere on the inward parameter annulus for small \(k\). The normalization makes \(X\) real on its physical angular slice. Uniformity in the incident angle follows from the bounded sine and cosine on a strip of width \(A\).

**What worked.** Two scalar wave estimates take the small physical field error across the full possible annulus. The argument controls field values at the singular end; uniform bounds for its Hessian or for a rival are unnecessary.

**Where it stops.** If \(f'\) is unbounded and no replacement integral control is available, the constant used to absorb the perturbation in (2) may diverge as \(T\uparrow A\).

## Experiment 3. Lift almost every path and exclude a shell

Fixed-shape low-frequency phase exclusion gives \(D'\subseteq D\). Suppose the nesting is strict, with touching already disposed of by the planar hard-contact argument. Let \(P\) be the at most countable set of critical values \(f(t)\) from the whole annulus \(r<|t|<\infty\). For any \(z\in E'\cap D\) avoiding \(P\), take a path from an exterior base point to \(z\) inside \(E'\setminus P\). A connected open planar set stays path connected on removing a countable set: cover an initial compact path by finitely many overlapping disks, pick transition points outside the countable set and connect them inside each disk by two segments with an intermediate point outside the countably many forbidden rays.

Lift the path from the true exterior inverse chart until a first obstruction. Before any obstruction the lift remains regular and solves the usual local inverse problem. It cannot run to infinity over a bounded path by the exterior affine asymptotics. Its cluster set at a first obstruction is a nonempty compact connected set of preimages of the terminal physical value, using the continuous extension of \(f\) to \(|t|=r\). An interior preimage is regular and extends the lift. Thus a failed lift has its whole cluster set on the inner circle. No connected subset of that circle having more than one point can map to one constant: it contains an arc, and a holomorphic function continuous to an arc on which it is constant extends by Schwarz reflection and must be constant. Therefore the cluster set consists of one \(t_0\).

On the final portion of the path inside \(|t|<1\), start (1) at its last crossing of the true unit circle. The image of that last crossing lies in the open \(E'\). Both independent coordinates remain admissible on this segment. The limiting value \(p=f(t_0)\) is an interior point of \(E'\), since the original compact path lay there. Experiment 1 excludes this escape. Thus every such path has a lift all the way to its endpoint.

Along that lift the continued cylinder field equals the physical field \(u'\) after local inversions, by unique continuation from the common exterior. Since \(z\in D\), an endpoint over \(z\) cannot have \(|t|\ge1\). Equation (3) gives \(\Re u'(z)\ge1/2\). By continuity and density this holds on the whole nonempty shell \(D\setminus\overline{D'}\). The integral of \(u'\) there is zero by the Helmholtz equation and the two Neumann traces, a contradiction. The empty rival would give the incident wave zero normal derivative at the directional support point of \(D\) and is excluded. This proves the theorem.

**What worked.** Analytic foliation rules out loss of an inverse path at a physically accessible natural end, while positivity on every possible sheet removes any need to locate an extremum of a degenerating rival.

**Where it stops.** This proof gives a threshold for each fixed chart under its two stated hypotheses. If only some arcs of the inner circle are singular, the foliation may select an adjacent already continuable arc, and global path trapping is unproved. Arbitrary analytic maps can also have unbounded radial distortion or smaller inward radii tending to zero under approximation. No limiting uniqueness for such a fixed reference shape follows.

## Experiment 4. Identify the exact permitted singularity at a finite accessible endpoint

The scalar Jacobian of the two real phase components gives a shorter and stronger local replacement for Experiment 1. Let \(A'=\Re u'\), \(B'=\Im u'\). Both have split-coordinate holomorphic continuations on the above independent paths: conjugating the physical boundary representation produces the incoming Hankel branch for \(\overline{u'}\), with the same two sets of kernel singularities. Form the holomorphic determinant \(J\) of the physical \(x,y\) derivatives of \(A',B'\) there. Its germ is nonzero as a holomorphic function on every continued branch, since the physical Jacobian is nontrivial for a nonempty hard obstacle by [the far-field calculation](exposed-patches.md). The same conclusion follows by transporting an identically zero germ back along the chosen path. The true Neumann condition gives \(J(f(t),h(t))=0\) by the identity theorem, initially on the unit circle and subsequently along the lifted path.

At a finite accessible end as in Experiment 1, put \(J_0(z,t)=J(z,h(t))\) on the endpoint bidisk. This is a nonzero holomorphic germ because \(h'\ne0\). Remove its maximal factor \((t-t_0)^m\). Its restriction at \(t=t_0\) is now a nonzero holomorphic function of \(z\), and it vanishes at \(z=f(t_0)\) by continuity from the incident graph. The Weierstrass preparation theorem gives a monic polynomial in \(z-f(t_0)\) with holomorphic coefficients in \(t-t_0\). Its roots have convergent Puiseux expansions near \(t_0\). On a smaller open angular sector containing the inward radial approach, the branch \(f(t)\) is one of these roots by the identity theorem; use a squarefree factor and a slit on the exterior side of its parameter disk to select the branches. Equivalently there is a finite \(q\ge1\) such that \(f(t_0+\zeta^q)\) on a selected sector extends holomorphically to \(\zeta=0\). The polynomial root extends across other nearby points of the inner circle. Thus a full natural boundary is impossible, exactly as required in Experiment 3.

**What worked.** The physical Jacobian equation gives an actual restriction at the chosen endpoint. Every continuous finite chart end that is accessible in the rival's open exterior must be a convergent Puiseux germ on the approach. An isolated essential singularity, a logarithmic singularity, and a flat nonanalytic end each fail this test.

**Where it stops.** Finite algebraic ramification is compatible with the test; for example a root of \((z-z_0)^q=t-t_0\) solves its own analytic curve equation. Ordinary analytic arcs are also accessible to continuation. Their presence may require continuing geometry and estimates on further sheets.

## Experiment 5. Allow unbounded endpoint derivatives

In the theorem, bounded \(f'\) may be replaced by continuity of \(f\) up to the inner circle together with the weaker finite bound

\[
 M=\sup_{\theta\in\mathbb R}\int_{-A}^{A}
 \left|e^{s+i\theta}f'(e^{s+i\theta})\right|\,ds<\infty.
\]

Indeed the forcing in the d'Alembert formula is multiplied by \(K\) and integrated on subtriangles of the characteristic domain. With \(x=s-\eta,\ y=s+\eta\), the absolute integrand factorizes into the two radial stretch factors from the same fixed real angle. The unrestricted square integral of their product over \(x,y\in[-T,T]\) is at most \(M^2\). The change of variables has Jacobian of absolute value \(1/2\) in the reverse direction. For the even physical reflection split the domain into \(s\ge0\) and \(s<0\), apply the same argument after reflecting each half, and add the bounds. Thus on either wave triangle its total absolute coefficient mass is \(O(M^2)\), uniformly for every \(T<A\). Both absorptions in Experiment 2 still work, yielding (3). The path and Puiseux arguments require only the separately stated continuity.

For example add a small term \(\delta(1-r/t)^{1/2}\), on the branch positive at infinity, to the lacunary-wall family of the companion note. The derivative of the added term can grow like \((s+A)^{-1/2}\), uniformly integrable on every radial segment. The sum remains continuous to the inner circle; no continuable angular arc exists because the new term is analytic across the circle except at the one angle and the original lacunary map has a full natural boundary. For sufficiently small coefficients it is still an exterior conformal map up to the true wall: its perturbing Laurent coefficients and their first absolute moments are \(O(\epsilon+\delta)\) at unit radius, yielding a global exterior Lipschitz perturbation smaller than one. Its derivative is unbounded on the inner edge, so this genuinely enlarges the class in the initial statement.

**What worked.** Two-dimensional characteristic integration only requires bounded total radial stretch of the chart, and handles arbitrary pointwise derivative growth with this integrability.

**Where it stops.** If the radial stretches are unbounded in the supremum over directions, the global positive real-part estimate does not follow from this domination. This criterion alone does not identify the behavior of arbitrary analytic charts with thin, long interior passages.

## Experiment 6. The exceptional parameter \(t=0\) and the plane wave at complex infinity

Here the fixed frequency may be arbitrary. In Experiment 4 the coordinate \(h(t)=f^*(1/t)\) was required to be finite. At \(t=0\) it has the pole \(h(t)=a/t+\bar a_0+O(t)\) coming from physical infinity. Suppose a branch of the continued true chart can be followed from the unit wall, with its physical value \(z=f(t)\) in the actual rival exterior along the path, to a punctured Puiseux neighborhood of zero. Assume this branch has a finite limit \(p\) there and admits a convergent finite Puiseux series (arbitrary higher terms are allowed). If \(p\in E'\), this accessible end is impossible.

Indeed in split coordinates the incident wave is \(\exp(\lambda z+\mu w)\), \(\lambda=ik e^{-i\alpha}/2,\ \mu=ik e^{i\alpha}/2\). Continue (1) into that neighborhood, writing \(V^s\) for the scattered part. Then

\[
 \left(\lambda\frac{f'}{h'}-\mu\right)e^{\lambda f+\mu h}
 = V^s_w(f,h)-\frac{f'}{h'}V^s_z(f,h).
\]

The finite Puiseux expansion implies \(f'/h'\to0\) on the parameter root sheet. A sufficiently small root-disk maps into a compact subset of \(E'\), since \(p\) is interior. On that sheet turn along a fixed small circle to reach a radial ray on which \(\Re(\mu h)>c|h|\), then tend to zero along the ray. In particular this short continuation stays in the two allowed physical coordinate sets. With \(w=h\to\infty\), the Hankel boundary representation and its first derivatives are \(O((1+|w|)^C e^{C\sqrt{|w|}})\) for these \(z\). To see this directly, for each source point \(y\in\partial D'\) the product \(\xi=(z-y)(w-\bar y)\) has modulus comparable to \(|w|\); the compact \(z\)-patch avoids all such \(y\). The continued logarithms of \(\xi\) have bounded arguments on the chosen ray, uniformly on the compact source boundary after the fixed preceding continuation. The series of \(J_0(k\sqrt{\xi})\), its logarithmic companion in \(Y_0\), and their finitely many needed source/field derivatives give a polynomial times \(e^{C\sqrt{|w|}}\), even if the Hankel branch has shifted by a fixed multiple of \(J_0\). Integrating the bounded boundary densities preserves the stated growth. The left side instead grows at least \(c'e^{c|w|}\) since \(\mu\ne0\), a contradiction.

**What worked.** The reflected physical infinity provides an exponential distinction between the full incident plane wave and the outgoing boundary layer in asymmetric split coordinates. A finite accessible Puiseux end at \(t=0\) therefore cannot land inside a rival exterior, at any positive \(k\).

**Where it stops.** This statement concerns a sheet that can actually be reached from the true wall with the two characteristic coordinates admissible. A different component of the preimage of the rival exterior need not meet that true wall. The exclusion at the point also provides no uniform lower bound on the distance of a rival boundary from it as \(k\downarrow0\).

## Experiment 7. Exhibit an interior end compatible with all local continuation tests

Fix \(r=1/2\) and take the branch positive at infinity in

\[
 f(t)=t+\epsilon(1-r/t)^{3/2}.
\]

For sufficiently small \(\epsilon>0\) this is univalent on the entire closed exterior \(|t|\ge r\). Indeed the Taylor coefficients \(b_n\) of \((1-z)^{3/2}\) satisfy \(\sum n|b_n|<\infty\) (the tail is \(O(n^{-5/2})\)). The global difference quotient of the perturbation there is at most \(\epsilon r^{-1}\sum n|b_n|\) by the inverse-power difference bound. The true unit-circle image is a regular analytic Jordan wall. Every interior circle \(r<s<1\) maps entirely inside the true obstacle. Yet the inner convergence circle has only one singular point, at \(t=r\), and at that point the finite limit is a convergent nonintegral Puiseux branch. The other arcs continue analytically. Thus the inner-contour test fails, the natural-boundary trapping test fails, and the local physical-accessibility test permits the singularity. A normalized surface for this example is obtained from \(\zeta^2=1-r/t\), with \(t=r/(1-\zeta^2)\) and \(f=r/(1-\zeta^2)+\epsilon\zeta^3\). At \(\zeta=0\) both \(dt/d\zeta\) and \(df/d\zeta\) vanish; merely counting critical points of the pulled-back static coefficient on this normalized surface therefore adds a point absent from the original two-saddle count.

**What worked.** The example realizes a specific permitted branch type at positive radius, with a bounded derivative and finite total radial stretch. The remaining difficulty survives very smooth control of the chart and is independent of neck resonances.

**Where it stops.** This demonstrates failure of the single annulus tests. It does not produce a rival or disprove uniqueness of the example. Continuing around algebraic branch points on a normalized surface, with global control of field branches, is a different step.

## Experiment 8. Remove all finite ramification at an accessible low-frequency end

Assume again the bounded derivative hypothesis in the introductory theorem. For any \(T<A\), differentiating the exterior d'Alembert formula in its time \(\eta\) on the reflected triangle requires only first derivatives of the initial displacement, the initial velocity, and line integrals of the bounded inhomogeneity on the two characteristics. Experiment 2 already bounded \(H\) there independently of \(T\). Consequently \(|H_\eta(0,\eta)|\le C_A\eta_k\) for all \(|\eta|<A\). The exterior complex wall trace \(g(t)=U(0,\theta+i\eta)\), \(t=e^{i\theta-\eta}\), thus has

\[
 g'(t)=ik a(e^{-i\alpha}-e^{i\alpha}t^{-2})+O_A(\eta_k)
\]

uniformly near \(|t|=r\) on its open annulus; the factor \(1/t\) in converting derivatives stays bounded since \(r>0\). In particular \(|g'(t)|\ge c k\) there, uniformly in incidence. On the hypothetical rival branch, differentiating \(g(t)=V(f(t),h(t))\) and using (1) gives

\[
 g'=2f' V_z=2 h' V_w.
\]

At a finite endpoint \(p=f(t_0)\) in the open rival exterior, \(V_z,V_w\) are holomorphic on the local bidisk. Since \(f'\) is bounded, \(|V_z(f(t),h(t))|\ge ck/(2\sup |f'|)>0\), and continuity gives the same strict bound in the limit. Thus the holomorphic ordinary differential equation \(dz/dt=h'(t)V_w(z,h(t))/V_z(z,h(t))\) is nonsingular near \((t_0,p)\). Its leaf there projects regularly to \(t\). The incident bounded graph and its limit lie in the same leaf chart, which continues \(f\) holomorphically **through \(t_0\) itself**. This excludes each genuine finite positive-radius singularity from a physically accessible lift at sufficiently small \(k\), including isolated algebraic branch points. A path may still leave the original annulus through one of its genuinely regular arcs.

**What worked.** First-derivative control of the complex wall trace upgrades the any-frequency Puiseux obstruction to exact holomorphic removability at small frequency. No Hölder norm of the rival enters this statement.

**Where it stops.** The point must lie in the open rival exterior. A hard wall can stop the path before it reaches the singularity. For the particular shape in Experiment 7, the new [single-branch-oval.md](single-branch-oval.md) rules out those earlier contacts for every incident direction and also handles a limiting point on the rival boundary. This extra proof uses the particular geometry.
