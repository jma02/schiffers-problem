# One prescribed traveling plane distinguishes all rational exterior maps

Let \(f_i\) be rational functions regular and univalent as sphere maps on the closed exterior of the unit circle, with simple poles at infinity. Write \(D_i\) for the filled Jordan solids with these exteriors. For every \(k>0\) and every real incident direction \(d\in\mathbb S^1\), equality of the two full complex sound-soft columns implies \(D_1=D_2\). The rational functions can have arbitrary degrees and different poles, including poles at zero. The walls need not be nested.

The proof uses the [continuation and covering argument](rational-no-centered-pole.md), the [ordered primitive bounds](one-sided-rational-covering-test.md), and the two Laplace tests for tracks at [equal](equal-track-laplace-test.md) and [unequal](unequal-track-laplace-test.md) pole orders. The new step is to distinguish the native incident exponential from the term forced by a zero identity at a centered pole, even after arbitrary changes of branch.

## 1. Traces and changes of branch

Use the physical coordinates \(Z=x_1+i x_2,\ W=x_1-i x_2\), and put
\[
 \lambda=k^2/4,\qquad \eta=ik(d_1-i d_2)/2,\qquad
 \sigma=ik(d_1+i d_2)/2,\qquad P(Z,W)=e^{\eta Z+\sigma W}.
\]
Thus \(\eta\sigma=-\lambda\). For either map set
\[
 A(t)=f(1/t),\quad B(v)=f^\#(v)=\overline{f(\bar v)},\quad
 G(t,v)=U(A(t),B(v)).
\]
Start at the physical rim germ \(t=v=1\), with \(G(t,t)=0\) and \(G_{tv}=-\lambda A'(t)B'(v)G\). Delete all the poles of \(A\) or \(B\) from the parameter sphere.

Use the continuation proved in [Sections 1 and 2 of the uncentered case](rational-no-centered-pole.md). The two sets of deleted points may now overlap at zero and infinity. The continuation proof uses compact paths in the complement and the two physical regions on opposite sides of the unit circle, so it applies without change. We recall precisely which conclusions we need. Call a physical trace small if its bound is \(C\exp(C\sqrt{1+|z|})\) in its large variable. Throughout the proof sector estimates are uniform on each fixed bounded interval of unwrapped arguments, with constants allowed to depend on that interval and the initial access.

Fix a large positive \(Z_*=A(t_*)\) on the native determination, with the path to \(t_*\) in the unit interior after leaving the rim. A terminal inverse branch \(v\) of \(W=B(v)\) near a pole is to be reached by any given path. Choose also a direct access to that same local branch, exterior for \(v\to\infty\), interior for a finite pole. Then along the terminal branch
\[
                 G_{\rm given}(t_*,v)=G_{\rm dir}(t_*,v)
                         +M(t_*,v)+E(W).                              \tag{1}
\]
Here \(M\) is a solution of the same mixed equation and diagonal zero identity, on the **direct** histories, with small entire horizontal trace \(M(t,1)=H(A(t))\). The error \(E\) is small on the logarithmic exterior of \(W\) on this determination.

Indeed the difference of the two vertical histories is a loop followed by the direct history. Continuing both variables around the loop changes the original germ by a sum of two diagonal-zero germs with, respectively, small entire horizontal and small entire vertical traces. The latter gives a small error by rectangular Goursat integration with one physical length bounded. Continuing only the second variable instead adds the integral of the diagonal derivative against the regular Bessel kernel along a fixed extra first-variable history. At \(t_*\) this too is small, and entire in \(W\). These identities continue with the same histories over the full lifted terminal sector. The model \(M\) remains small entire in \(Z=A(t)\) at any fixed \(v\) after a compact vertical history. This follows by rectangular integration from its horizontal entire edge along straight \(Z\)-segments and that vertical history. In particular its horizontal determinations can always be chosen to agree with the diagonal continuation.

We will use the Laplace transform on the terminal branch at a sufficiently large positive \(W_0\),
\[
             F(Z,\zeta)=\int_0^\infty e^{-\zeta y}U(Z,W_0+y)\,dy .
\]
The notation applies also to the individual solutions in (1). Initially \(\Re\zeta\) is large enough for absolute convergence. Three elementary rules will be useful.

1. A sublinear exponential bound \(C\exp(C|W|^\gamma)\), \(\gamma<1\), on the lifted exterior gives holomorphic continuation of \(F\) along all paths avoiding zero, by rotating the terminal ray and using compact connecting arcs.
2. Transport of a vertical trace along a **fixed compact horizontal path** preserves exponential bounds and preserves sublinear bounds with \(\gamma\ge1/2\). The rectangular series costs at most \(C\exp(C\sqrt{|W|})\). The same applies interchanging the variables. On a physical exterior edge this applies also to the difference from \(P\), which satisfies the mixed equation.
3. Transport from \(Z_*\) to \(Z_0\) multiplies the singular part of \(F\) away from zero by
\[
                   \exp(-\lambda(Z_0-Z_*)/\zeta).                     \tag{2}
\]
Indeed \(\zeta F_Z+\lambda F=U_Z(Z,W_0)\). Integration gives the stated multiplier and an additive function holomorphic for \(\zeta\ne0\). In a parameter chart the right side becomes the parameter derivative and the \(\lambda F\) term acquires the factor \(A'(t)\). Thus no inverse is needed along the compact path. The bounds in rule 2 justify the initial calculation on a sufficiently far right half-plane. In particular a vertical incident residue \(P(Z_*,W_0)\) at \(\sigma\) transports to \(P(Z_0,W_0)\).

## 2. Which pole was reached?

We prove the following distinction for **two equal continued vertical germs** arising from the same physical input and the same \(Z_*\). A branch ending at \(v=\infty\) for one map cannot equal a branch ending at a finite pole for the other.

First consider finite poles of \(B\). At a nonzero finite pole every term in (1) is small. At zero with pole order \(m\ge1\), the direct solution and \(M\) satisfy the bound
\[
                  C\exp(C|W|^{(1+1/m)/2}).                            \tag{3}
\]
Here are the estimates. On direct interior access the moving point \(A(v)\) is in the physical exterior, with lifted path length \(O(1)\) at a nonzero pole and \(O(1+|W|^{1/m})\) at zero, by the local inverse expansion. The \(B\)-length is \(O(1+|W|)\). Propagate \(U_Z\) by integrating it from the moving zero to \(Z\) in the equation for \(\partial_v U_Z\). The ordered primitives along the moving path and a return to \(Z_*\) give the product of the two length bounds to the \(j\)-th power times \(C^j/(j!)^2\) at iteration \(j\). For the native solution use a return along the lifted exterior path to the fixed chart. The initial horizontal derivative is bounded on compact parts and costs at most \(C\exp(C|W|^{1/m})\) at a centered end. For \(M\) the corresponding derivative is small entire. This proves (3), including \(m=1\), as in the [ordered estimates for a centered pole](one-sided-rational-covering-test.md). For turns at infinity use the same estimates with a bounded angular change on a large initial circle and terminal Puiseux rays. Thus every finite end has at most exponential growth, and only a simple pole at zero can fail to have sublinear exponential growth.

Now let the first branch return to infinity and suppose it coincides with a finite end of the second map. In particular both vertical traces have at most exponential growth on all lifted sectors, by continuation of their common germ. Write (1) for the returning branch. Its direct trace equals \(P(Z_*,W)\) plus a small error by the physical compact-layer formula. Thus \(M(t_*,v)\) has at most exponential growth too. We claim its vertical transform continues along every path avoiding zero.

* If \(f(0)\) is finite then \(A(v)\) has bounded variation along the final exterior ray. The ordered primitive bound with small entire initial data gives a small vertical trace, as in the uncentered case.
* If \(f\) has a pole at zero of order \(m\), the diagonal for \(M\) at \(v\to\infty\) has \(W=B(v)\sim c_1v\), \(Z=A(v)\sim c_2v^m\), with nonzero constants. Its horizontal edge at \(W=W_0\) is small entire. For \(m\ge2\) apply [Section 5 of the unequal-order test](unequal-track-laplace-test.md), translating the axes to \(Z_*,W_0\). For \(m=1\) the track has the form \(Z=cW+\delta(1/W)\) with \(\delta\) holomorphic. Apply the [equal-order test](equal-track-laplace-test.md) with small horizontal edge at the prescribed translated origin, and transport by (2) to \(Z_*\). The vertical growth required there follows from rule 2. In both cases the joint identity is available on the appropriate product since the model is entire in \(Z\) and its diagonal identity continues along the direct \(v\)-history.

This proves the claim. Consequently the common transform at \(Z_*\) is
\[
            \frac{P(Z_*,W_0)}{\zeta-\sigma}
              +\text{a germ continuable holomorphically along
                       every path avoiding zero}.                    \tag{4}
\]
In particular the second branch cannot end at any of the sublinear finite ends.

It remains to treat a simple pole at zero of the second map. Write (1) for it and discard \(E\), which is holomorphically continuable after transformation away from zero. The sum \(G_{\rm dir}+M\) has the true diagonal zero identity on the direct interior histories. Its diagonal as \(v\to0\) has
\[
                      Z=cW+\delta(1/W),\qquad c\ne0,
\]
because both \(A\) and \(B\) have simple poles there. At fixed \(W_0\) its horizontal edge on the corresponding \(t\to0\) branch is \(P(Z,W_0)\) plus a small error. Indeed the direct horizontal trace at \(v=1\) has this incident term with \(W=B(1)\), by the physical exterior formula, and transport along the fixed direct vertical history preserves the bound on the difference. The added horizontal trace of \(M\) is small entire. To match the diagonal determination, continue \(t\) from \(t_*\) back on its access and then along the same interior path as \(v\), staying on the exterior horizontal charts. The inverse at \(t=0\) is simple, and the terminal horizontal and vertical histories give the product of logarithmic exteriors required in the equal-order test.

Translate to \(Z_0=cW_0+\delta(0)\), taking the branch near this point reached from the diagonal at \(W_0\). Rule 3 transports (4), with the discarded error absorbed, to a pole of coefficient \(+P(Z_0,W_0)\) at \(\sigma\). But the [equal-order test](equal-track-laplace-test.md) applied to the sum gives a transform continuable away from zero and \(c\eta\), with principal coefficient \(-P(Z_0,W_0)\) at \(c\eta\) and remainder at most logarithmic on final radial access. If the points differ, continue to \(\sigma\) avoiding \(c\eta\) to get a contradiction. If they coincide, the opposite nonzero coefficients contradict each other. The two coefficients use the **same** translated origin for every value of \(\delta(0)\). This proves the distinction.

## 3. Recovering one rational function

Suppose now the measured columns agree. Rellich and continuation give the same native germs at large real \(Z_*=W_*\) on conjugate physical paths. Remove from the \(W\)-sphere infinity, the critical values of both \(B_i\), and the images under each \(B_i\) of the punctures for its own parameter problem. Choose \(W_*\) outside this finite set and large enough to lie on all the terminal inverse charts. The \(B_i\) give connected unbranched finite coverings there.

For every based loop the two vertical continuations agree. Continue farther on a common positive ray to sufficiently large \(W_0\) and then on lifted sectors. By Section 2 one lifted loop returns to its native root exactly when the other does. Indeed the simple pole at infinity has a unique large inverse there, and every other root lies near a finite pole. Equality of the two stabilizers identifies the connected coverings, by matching the endpoints of lifted paths. This biholomorphism extends across the finitely many punctures, because each cluster set is connected and contained in a finite fiber. The resulting sphere automorphism fixes infinity and is affine, as in [the covering argument](rational-no-centered-pole.md). Conjugating back, there is one rational function \(f\) representing both physical exteriors on the outsides of two circles
\[
                       \Gamma_i=\{t:|t-c_i|=R_i\}.
\]
Every finite pole of \(f\) lies strictly inside both disks.

## 4. Distinct centers

Assume \(c_1\ne c_2\) and relabel so that \(R_1\ge R_2\). Choose a unit \(e\) close to \((c_1-c_2)/|c_1-c_2|\) such that the ray from \(z_0=c_1+eR_1\) outwards in direction \(e\) is strictly exterior to disk 2. Require that the segment from \(z_0\) to \(c_1\) avoid \(c_2\) and all finite poles except possibly its endpoint \(c_1\). The segment stays exterior to disk 2 or enters it once, with the possibility of ending on the rim. The second physical field must vanish on the exposed first arc, by continuation along the common exterior ray from infinity. The zero identity therefore starts along
\[
 v=\bar c_1+\bar e r,\quad t=c_1+e R_1^2/r,\qquad
 W=f^\#(v),\quad Z=f(t),\qquad r\ge R_1 .                             \tag{5}
\]
The vertical edge at \(t=z_0\) has the native incident term plus a small error along this outer access and its terminal rotations.

If \(f(c_1)\) is finite, [Section 4 of the uncentered case](rational-no-centered-pole.md) applies directly. That part of the proof needs only the finite first endpoint and \(c_1\ne c_2\). The horizontal edge continues along the entire segment and a terminal disk using the second wall reflection \(v_2(t)=\bar c_2+R_2^2/(t-c_2)\) when inside disk 2. After subtracting the plane, rectangular integration gives a small error on the track, contradicting native vertical growth on a suitable terminal ray.

Suppose instead that \(c_1\) is a pole of order \(m\ge1\). It is strictly inside disk 2. The same continuation gives, at the fixed vertical coordinate \(v=\bar z_0\), a **small horizontal edge** on the determination of \(t\to c_1\) in (5). We supply the endpoint estimate. Up to the crossing use the native product of the second exterior charts. At the crossing start the second reflected identity with its physical conjugate parameter, using the conjugate of the actual segment from \(z_0\) to the crossing as the vertical access. Thus the vertical return to \(\bar z_0\) is on the prescribed product. After the crossing
\[
                     v_2(t)=\bar c_2+R_2^2/(t-c_2)
\]
stays in the conjugate exterior and tends to a finite exterior point. In its logarithmic exterior chart use
\[
   \partial_t U_W(f(t),W)
       =-\lambda f'(t)\int_{f^\#(v_2(t))}^{W}U_W(f(t),\xi)\,d\xi .
\]
The moving lower endpoint has bounded physical length and remains in a compact part of the lifted chart with an initial crossing collar. The final return path to \(f^\#(\bar z_0)\) can follow that history backwards, then the prescribed exterior access. The initial derivative is bounded there by analytic crossing and rectangular continuation along the compact exterior paths. On the other side the length measured in \(f(t)\) up to a terminal point is \(O(1+|Z|)\) on the segment and its bounded terminal turns. Ordered integration as in Section 2, with variables exchanged, therefore gives \(C\exp(C\sqrt{|Z|})\) for this horizontal trace. The equation uses \(f'\) only as a multiplier, allowing critical points on the segment.

The two prepared edges and rectangular Goursat continuation give the same zero identity (5), including terminal rotations, by uniqueness from the exposed arc. For large \(v\) the track has \(W\sim c v,\ Z\sim d v^m\) with \(cd\ne0\), taking \(t=c_1+R_1^2/(v-\bar c_1)\). For \(m\ge2\) this contradicts the [unequal-order test](unequal-track-laplace-test.md) with small horizontal edge and native vertical incident term. For \(m=1\) it contradicts the [equal-order test](equal-track-laplace-test.md) with small horizontal edge. In the latter case one may translate both axes near the terminal track. Rule 2 preserves the small horizontal bound and the small vertical remainder after subtracting \(P\), so the vertical transform still has its nonzero incident pole. Thus distinct centers are impossible.

## 5. Concentric circles

Translate and rescale so that the smaller circle is the unit circle. If the radii differ and \(f\) has any nonzero finite pole, apply the [two-track theorem](two-pole-track-rigidity.md) at that pole. If it has none, \(f\) is a finite Laurent polynomial. The [finite Laurent theorem](laurent-against-semialgebraic.md), including its disk and ellipse cases, gives equality of the obstacles. Equivalently for order at least two use the [Fourier commutator](finite-level-commutator.md) on the smaller exterior with a second zero level. This completes the proof.

**Scope.** Both exterior maps here are rational on the parameter sphere. The proof uses a comparison of their finite coverings and does not supply such a covering for an unrestricted rival.
