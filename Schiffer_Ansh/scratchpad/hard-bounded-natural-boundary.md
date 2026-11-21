# A bounded natural boundary suffices for low-frequency hard uniqueness

Let \(D\) be a planar analytic Jordan solid with normalized exterior Riemann map \(f(t)=a t+a_0+O(1/t)\), \(a>0\). Suppose \(f\) extends single-valuedly and holomorphically to \(r<|t|<\infty\), for some \(0<r<1\), and

* \(\sup_{r<|t|\le1}|f(t)|<\infty\);
* \(|t|=r\) is a full natural boundary: no nonempty open subarc has a holomorphic continuation of \(f\).

Then there exists \(k_0(D)>0\), uniform in the single incident traveling plane-wave direction, such that for every \(0<k<k_0(D)\) this true hard obstacle is identified among all admissible \(C^2\) hard competitors with connected exterior. The inner limit function may be discontinuous or undefined pointwise. No bound on \(f'\), radial variation, or inner univalence is required.

## Experiment 1. Remove an arbitrarily oscillatory coefficient from the Neumann continuation

Let \(\gamma(s)\), \(0\le s\le1\), be the straight radial parameter path from \(a_*\) on the unit circle to any \(t\) with \(r<|t|<1\). Write \(F(s)=f(\gamma(s))\), \(H(s)=f^*(1/\gamma(s))\). Uniformly in the ray and its endpoint, \(F\) is bounded and \(H,H'\) are bounded; here the prime on \(H\) refers to the real path variable, since its argument ranges in a fixed compact physical exterior annulus. \(F'\) may be arbitrarily large. For the characteristic field \(G(x,y)=V(f(x),h(y))\) one has \(G_{xy}=-(k^2/4)f'(x)h'(y)G\) and \(G_x(t,t)=G_y(t,t)\). The genuinely exterior edge \(B(u)=G(a_*,\gamma(u))\) satisfies
\[
               \|B-1\|_{C^1([0,1])}\le \eta_k,\qquad \eta_k\to0 ,
\]
uniformly in the rays and incident directions. To verify, use a short fixed analytic wall collar near the initial point, where the physical low-frequency expansion and its first derivatives continue by the compact-strip estimate. On the remainder the moving characteristic comes from a compact subset strictly inside the actual exterior, uniformly away from its wall. Keep the other characteristic at a nearby exterior point first and use the physical separated layer expansion (\(O(k(1+|\log k|))\) for the scattered field and fixed derivatives on separated compact paths). Move that fixed characteristic to the wall anchor by the ordinary short rectangular Goursat equation from overlapping initial data in the bidisk. Its coefficients are bounded uniformly, and the radial \(H\)-path has bounded length. A finite wall atlas suffices. This also follows by the separated compact edges in [the inner-path continuation argument](rational-map-infinite-monodromy.md). The small physical shape and wave estimates concern only the fixed true obstacle.

On \(C^1([0,1])\), with the coordinate of a function there denoted by \(u\), use the operators
\[
        E_s Q=Q'(s)\,{\bf 1},\qquad
        (J_s Q)(u)=\int_s^u Q(v)H'(v)\,dv .
\]
Put \(g(s,u)=G(\gamma(s),\gamma(u))\). As a curve \(g(s)\) in that Banach space the exact equations imply the ordinary initial-value problem
\[
 g'= E_sg-c F'(s)J_sg,\qquad g(0)=B,\qquad c=k^2/4.       \tag{1}
\]
Indeed the Neumann relation supplies the value \(g_s(s,s)=g_u(s,s)\), and integrating \(g_{su}=-c F'(s)H'(u)g\) from \(u=s\) gives (1), on both sides of the diagonal. For each individually truncated radial path this agrees with analytic continuation of the initial wall germ by uniqueness of the characteristic equation, or by the two triangular constructions in the inner-path note. The operators \(E_s\) are uniformly bounded and strongly continuous. \(J_s\) is uniformly bounded and continuously differentiable in operator norm, with \(J_s'Q=-H'(s)Q(s)\,{\bf 1}\). None of these bounds differentiate the rough coordinate \(F\).

Write \(\Phi(\xi,s)=\exp\{-c(\xi-F(0))J_s\}\) and \(g(s)=\Phi(F(s),s)q(s)\). Differentiation cancels the \(F'\) term exactly, because \(J_s\) commutes with its exponential. The transformed equation is
\[
 q'=\bigl(\Phi^{-1}E_s\Phi-\Phi^{-1}\partial_s\Phi\bigr)q ,
\]
where the partial derivative keeps \(\xi\) fixed. For \(\xi\) in a fixed disk containing the range and the convex hull of all ray values, the exponential and its inverse differ from the identity by \(O(k^2)\) in norm; \(\partial_s\Phi=O(k^2)\) there by the differentiated exponential series. Since \(E_s{\bf 1}=0\), the transformed right side applied to \({\bf 1}\) is \(O(k^2)\). Grönwall gives uniformly
\[
       \|q(s)-{\bf 1}\|_{C^1}+\|q'(s)\|_{C^1}=O(\eta_k+k^2).
\]
In particular the missing inner edge is \(A(s)=G(\gamma(s),a_*)=L(F(s),s)\), where \(L(\xi,s)=(\Phi(\xi,s)q(s))(0)\). On the same fixed complex disk \(L-1,L_s=O(\eta_k+k^2)\), \(L_\xi,L_{\xi s}=O(k^2)\). These statements refer to partial derivatives, so there is no \(F'\) term.

For the outer reciprocal-conjugate path repeat (1) after interchanging \(x,y\). Its rough coordinate is \(\bar F(s)\), its bounded-derivative coordinate is \(\bar H(s)\). This constructs the missing outer edge in the same form. In the final real-slice Riemann formula, each characteristic edge integral is of the form \(\int_0^1 M(F(s))\,dA(s)\), or its reflected analogue, where \(M\) is a single-valued entire Riemann kernel with other arguments fixed in a bounded set. \(M,M'\) are bounded uniformly on the fixed disk for \(k\le1\). To estimate the integral, take the scalar primitive
\[
       P(\xi,s)=\int_{F(0)}^\xi M(v)L_\xi(v,s)\,dv .
\]
Then \(P,P_s=O(k^2)\) and
\[
 \int_0^1 M(F)\,dA
   =[P(F(s),s)]_0^1+
      \int_0^1 [M(F(s))L_s(F(s),s)-P_s(F(s),s)]\,ds .
\]
This has size \(O(\eta_k+k^2)\), irrespective of \(\int|F'|\). The Riemann formula's remaining term is the physical wall value \(1+O(\eta_k)\) times \(R=1+O(k^2)\) at bounded arguments. Therefore
\[
                \sup_{r<|t|\le1}|U_k(t)-1|=o(1).          \tag{2}
\]
Here \(U_k\) is the single-valued actual continuation on the annulus: on each smaller closed subannulus this already follows by compact-cylinder continuation from the wall. The radial construction gives that same branch by starting at the corresponding physical wall germ.

**What worked.** The unbounded derivative enters through a single complex scalar driver multiplying one bounded integral operator. Its exponential removes that driver. A scalar primitive removes the same derivative from the final reconstruction. **Where it stops.** The constants currently depend on the bound for the actual \(F\) along the selected paths; bounding \(F\) only on the physical unit circle gives no such estimate.

## Experiment 2. Prohibit escape without a continuous inner limit

Assume a strictly nested equal-data rival \(K\). The usual small-frequency phase-current argument gives containment; touching implies full equality by planar contact. Lift a compact physical path in \(E_K\) avoiding the at most countable critical values of \(f\) in \(|t|>r\), starting in the physical exterior chart. As in [the earlier natural-boundary lifting proof](natural-boundary-foliation.md), paths of this type reach every candidate exterior point in \(D\) apart from the countably many critical values. If the lift were to fail at a first time, its physical image would tend to \(p\in E_K\). Infinity in the parameter is excluded by the exterior affine behavior. A cluster point in the open annulus is a regular preimage and continues the lift by a local inverse: once the lift enters a sufficiently smaller inverse disk with the remaining physical path in its fixed image, uniqueness keeps it on that inverse. Thus all cluster points lie on \(|t|=r\). Their set is compact connected by the nested closures of continuous terminal path segments.

There is only one such cluster parameter. Otherwise this connected subset contains a nontrivial circular arc. For every angle in the interior of a smaller arc the lifting path approaches that boundary radius along a sequence on the *exact* radial line: arbitrarily late path segments come near points on both sides of that angle, and angular continuity supplies crossings. If the cluster set is the entire circle, it suffices that this hold on *some* open arc. For precision, the angles occurring infinitely often on the path include the relative interior of every proper limiting arc unless the path connects its two sides by the complementary long arc instead infinitely often; in the latter case all the interior angles of that long complementary arc occur infinitely often. Equivalently choose a continuous real lift of the tail's argument on the time interval. If it is unbounded, every angular class is crossed at arbitrarily late times in that unbounded direction. If it is bounded, its real cluster set is an interval, and every interior value of that interval is crossed arbitrarily late. A nontrivial circular cluster set therefore always supplies an interval of such angles. At those crossings \(f(t)\to p\).

Now \(B_p(\zeta)=\zeta(f(r/\zeta)-p)\) is bounded holomorphic on the unit disk, with \(B_p(0)=ar\ne0\). Its radial limits exist almost everywhere: its Taylor coefficients are square summable by the uniform radial \(L^2\) bound, hence its radial values are the Poisson integrals of an \(L^2\) boundary function and converge at that function's Lebesgue points. Thus the preceding radial subsequences give boundary value zero on an arc almost everywhere. This is impossible. If \(M>\|B_p\|_\infty\), subharmonicity of \(\log|B_p|\) gives the uniform upper bound \(\log(M/|B_p(0)|)\) on the circular mean of the nonnegative \(\log(M/|B_p|)\). Fatou's lemma excludes boundary limit zero on a set of positive length. This proves the singleton assertion, without assuming pointwise boundary values beforehand.

Let \(t_0\) be the resulting limit. Since \(h=f^*(1/t)\) is regular univalent near \(t_0\), \(h(t)\to h(t_0)\) on this lift. Eventually the independent coordinates \(f(t),h(t)\) stay in a small bidisk compactly inside the physical rival exterior product. The continuing split Jacobian of \(\Re u_K,\Im u_K\) is a single holomorphic branch \(J(z,w)\) there. Its germ is nonzero, since its analytic continuation back to the physical sheet has independent gradients on some far oblique ray. The true Neumann condition gives \(J(f(t),h(t))=0\) along the continuing graph, starting at the last crossing of the true unit circle where the competitor exterior contains a whole true-wall collar. This identity holds on open germs along the path. The choice of one final bidisk is legitimate since both endpoint coordinates now have limits inside their respective exterior domains.

Remove a maximal factor of \(w-h(t_0)\) from \(J\) if needed. Weierstrass preparation in \(z-p\) gives a nontrivial finite local analytic curve over \(w\), with its finitely many branch values avoided except possibly \(w=h(t_0)\) after shrinking. More explicitly at that \(w\) the remaining function of \(z\) is not identically zero, and it vanishes at \(p\) by the lifted zeros. On a small \(t\)-disk at \(t_0\) each such Puiseux branch is single valued on its intersection with \(|t|>r\) after choosing the compatible determination, since that one-sided lens is simply connected and omits its branch center. At a sufficiently late lift point its local graph equals the actual \(f\) by the root factorization. The identity theorem extends equality through that connected lens. The chosen local branch extends holomorphically through neighboring points of the inner circle away from \(t_0\). This contradicts the full natural boundary. This last step does not assume that the original \(f\) was even continuous on the lens's circular edge.

Thus every needed physical path lifts. Its terminal value in \(D\cap E_K\) is covered by an inner parameter value since the exterior conformal sheet misses \(D\). The two fields agree along the lift. By (2), \(\Re u_K\ge1/2\) on the shell \(D\setminus\bar K\), first away from the countable exceptional values and then everywhere by continuity. But the integral of \(u_K\) in that smooth shell is zero by the Helmholtz equation and the two Neumann traces, including on the true wall. The shell has positive area for a strict rival. This contradiction proves the theorem.

**What worked.** Radial boundary uniqueness controls inverse-path cluster arcs; a single accessible endpoint then gives an actual holomorphic continuation through an adjacent arc by a local Puiseux factor. **Where it stops.** If a whole arc is a priori continuable, finding a regular point on that arc is consistent with the geometry. This theorem does not require or assert any uniform low-frequency threshold under physical-wall-only analytic approximation.
