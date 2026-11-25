# Uniform returning sheets near an arbitrary finite exterior Laurent chart

Let \(g(t)=at+a_0+\sum_{l=1}^p b_lt^{-l}\) be regular and univalent on the closed exterior of the unit disk, with Jordan image wall. Fix a compact set of physical parameters in positive wavenumber and incidence direction. Put \(f_m(t)=g(t)+m^{-P}t^{-m}\), with \(P\) as large as needed for the prescribed finite real smooth norm and \(m>p\). Then **one sufficiently large \(m\) excludes every strictly buried soft rival at each of the prescribed parameters separately**. The argument also gives same-point returns which exclude a non-containing rival under a simple-zero hypothesis on the base conormal.

## 1. Strip estimate on the actual physical conormal

In log coordinates \(t=e^{s+i\theta}\), the pulled-back physical soft field \(U_m\) solves
\[
           (\partial_s^2+\partial_\theta^2)U_m+V_m U_m=0,\qquad
       V_m=k^2 |t f_m'(t)|^2,\qquad U_m(0,\theta)=0 .
\]
Use \(T=((P-1)\log m+\log\log m+\log A)/m,\ L=2T\), where \(A\) is a sufficiently large fixed constant independent of \(m\). For \(0\le s\le L\) put \(w(s)=T-s/2\) and \(\|h\|_w=\sum_n e^{w|n|}|\hat h_n|\). The high factor in \(t f'_m\) has weighted norm \(m^{1-P}e^{-ms+mw(s)}\le A\log m\). The conjugate obeys the same bound, using the real \(s,\theta\) Fourier series. The finite base chart is uniformly bounded in all these norms, so \(\|V_m(s)\|_{w(s)}\le C\log^2m\). The same bound holds at negative \(s=-r,\ 0\le r\le T\) with width \(T-r\).

Let \(a_m=U_m(L,\cdot)/L\) and \(q_g=\partial_s U_g(0,\cdot)\). Then \(a_m\to q_g\) uniformly in physical parameters in unweighted angular \(\ell^1\). Indeed the surfaces and exterior pullbacks converge in arbitrarily prescribed finite norms upon choosing \(P\) sufficiently large. In more detail \(f_m\) converges in \(C^{j,\alpha}\) on a fixed outer collar whenever \(P>j+1\); its boundary remains regular Jordan by \(C^1\) openness and the exterior chart is univalent by degree one. The exact radiation problem truncated at a fixed enclosing circle can be pulled back by a smooth diffeomorphism matching these charts near the wall and the identity near the circle. The variational coefficient perturbations tend to zero; the limiting outgoing problem is invertible throughout the compact real band. Resolvent continuity and local Dirichlet elliptic estimates give \(C^2\) convergence of the fields up to this wall, and higher finite norms if needed. Thus the \(s\)-averaged first derivative \(a_m\) converges in \(C^1\) angularly to \(q_g\); \(H^1(S^1)\) bounds Fourier \(\ell^1\). The same reasoning gives physical \(C^1\) convergence of \(q_m=\partial_s U_m(0)\) itself.

The harmonic lift of boundary values \(0,L a_m\) has mode multiplier \(\sinh(|n|s)/\sinh(|n|L)\), at most \(e^{-|n|(L-s)}\), with the usual linear zero mode. Its norm in \(\sup_s\|\cdot\|_{w(s)}\) is \(O(L)\). The Dirichlet Green kernel for \(-\partial_s^2+n^2\) obeys \(0\le G_n(s,t)\le C L e^{-|n||s-t|/2}\) by its elementary hyperbolic-sine formula, splitting \(|n|L\le1\) and \(|n|L>1\). As \(w\) is \(1/2\)-Lipschitz, the integral inverse has weighted norm \(O(L^2)\). Multiplication by \(V_m\) is bounded in these Wiener spaces. Since \(L^2\log^2m\to0\), the weighted strip equation is a contraction and \(\sup_s\|U_m(s)\|_{w(s)}=O(L)\). The solution is physical by ordinary Dirichlet uniqueness on the thin strip (or the same integral contraction in the unweighted physical mode space).

Taking its boundary derivative at \(s=0\) gives
\[
        q_m=\frac{|D_\theta|L}{\sinh(|D_\theta|L)}a_m+e_m,\qquad
                    \|e_m\|_T\le C L^2\log^2m .
\]
Indeed the derivative Green kernel \(\sinh(|n|(L-t))/\sinh(|n|L)\le e^{-|n|t}\) pays the width difference \(w(0)-w(t)=t/2\). The zero-mode bounds are obtained by taking the limit. The natural angular-shift conclusion, requiring no separate analyticity assumption on the family of base conormals, is
\[
       \sup_{|h|\le T}\|q_m(\cdot+ih)-q_g(\cdot)\|_{\ell^1}\longrightarrow0 .
\]
The multiplier \(e^{-hn}|n|L/\sinh(|n|L)\) is uniformly bounded and tends to one on every fixed finite mode set. The compact set of \(q_g\) has uniformly vanishing \(\ell^1\) tails. If literal convergence in the norm \(\|q_m-q_g\|_T\) is desired, the base \(g\) is analytic and its physical solutions have a common positive analytic width at the wall on a compact band. Alternatively the unshifted comparison above already suffices.

**What worked.** The harmonic boundary multiplier and the Green derivative each pay for the required analytic shift, despite the perturbation having no fixed-width uniform analytic control. **Limit.** Unweighted physical convergence alone would not justify shifting \(q_m\) to angular depth \(T\).

## 2. Inward propagation and physical identification even through critical points

Propagate the Cauchy data \(0,q_m\) to \(s=-r\). In the decreasing widths \(T-r\), the free propagator \(\sinh((r-t)|D_\theta|)/|D_\theta|\) has norm at most \(r-t\) from width \(T-t\) to width \(T-r\). Duhamel's formula gives \(\sup_{0<r\le T}\|U_m(-r)/r\|_{T-r}\le C\), and replacing it by the harmonic Cauchy term costs \(O(T^2\log^2m)\). In that latter term the multiplier comparing \(a_m\) to \(U_m(-r)/(-r)\) is
\[
        {\sinh(|n|r)\over |n|r}\,
                          {|n|L\over\sinh(|n|L)} .
\]
It is at most one for \(r\le T\), and tends to one on fixed angular modes. Thus \(U_m(-r,\cdot)/(-r)\to q_g(\cdot)\) uniformly even for \(r\downarrow0\) and over the compact physical parameter set. All arguments may initially use slightly smaller angular widths to differentiate Fourier terms. At positive width this constructs the genuine local continuation; restriction to the real cylinder and ordinary interior elliptic regularity justify the endpoint values as well.

For a buried \(K\), any standing conormal at a mark with \(|q_g|\) bounded below has a nonzero inward starter. The pulled-back rival field \(U_K(f_m(t))\) solves the same elliptic equation wherever \(f_m(t)\in E_K\), **including at \(f_m'=0\)** by the chain rule. On the component accessible from the physical starter it equals the constructed \(U_m\) by unique continuation. Therefore a path with \(U_m\ne0\) after departure cannot hit \(\partial K\) before its endpoint. If the path starts physically inward and returns to the exterior of \(D_m\), it crosses the true wall a second time. At that crossing \(U_K=U_{D_m}=0\) because a buried rival is free on the whole true wall. This gives the contradiction without requiring a regular inverse chart at any critical point, a monodromy separation, or a sign calculation at the final exterior point.

For the outward terminal image along a constant-angle radial path take a \(\theta\) near a nonzero conormal mark with \(e^{-im\theta}\) parallel to the base outward normal \(e^{i\theta}g'(e^{i\theta})/|g'|\). Such angles occur in every fixed small arc for large \(m\) by winding of \(m\theta+\arg(e^{i\theta}g')\). At depth \(T\) the outward displacement relative to the base point is
\[
 {A\log m\over m}-T|g'(e^{i\theta})|+O(T^2).
\]
Taking \(A>(P-1)\max_{|t|=1}|g'(t)|\) makes this positive by a fixed multiple of \(\log m/m\), beyond the \(O(m^{-P})\) physical wall perturbation. The fixed regular chart has a tubular neighborhood, so this is an actual exterior point. Boundary Cauchy uniqueness, parameter compactness and conormal continuity give a common positive lower mark bound on a finite system of arcs; their orientations can be selected for each wave individually.

**What worked.** The contradiction is at a second point of the actual Dirichlet wall. Critical values on the parameter path do not obstruct the pullback of a hypothetical physical rival. **Limit.** Without an additional argument an arbitrary protruding rival's field need not vanish on every true-wall point.

## 3. A return to exactly the starting physical point

In fact each physical wall value \(f_m(t_0),\, |t_0|=1\), has an inward preimage at the preceding strip depth, uniformly over the whole wall. Put \(a=t_0 g'(t_0)\), \(c=m^{-P}t_0^{-m}\), \(t=t_0e^{-y/m}\), and \(\lambda=a/(mc)\). The exact return equation is
\[
 e^y=1+\lambda y H(y),\qquad
 H(y)={g(t_0)-g(t_0e^{-y/m})\over ay/m}=1+O(y/m).
\]
Here \(H'=O(1/m)\) on disks of radius \(O(\log m)\), uniformly in \(t_0\). Choose the principal value of \(\arg\lambda\), and set \(y_0=\log|\lambda|+\log\log|\lambda|+i\arg\lambda\). On \(|y-y_0|\le1\), the map
\[
             y\longmapsto\operatorname{Log}\lambda+\log y
                             +\log(H(y)+1/(\lambda y))
\]
has derivative \(O(1/\log m)\) and takes \(y_0\) to \(y_0+o(1)\). The latter two logarithms are the regular branches at positive \(y\) and at 1. The contraction theorem gives an exact solution, with
\[
 \Re y=(P-1)\log m+\log\log m+\log((P-1)|a|)+o(1),\qquad|\Im y|\le4 .
\]
Thus the straight segment in logarithmic coordinates from \(t_0\) to this preimage goes no deeper than \(T\) and moves tangentially at most \(4/m\). If \(|q_g(t_0)|\ge\gamma>0\), it is nonzero on the lifted field after departure for all large \(m\). At such a mark an arbitrary equal-data rival cannot leave a freely exposed true-wall point: the actual rival field agrees with the true zero value at the start, and must have that *same* zero value when returning to the same physical point along a lift on which the field is nonzero. The argument that no first rival contact can intervene is the pullback argument from Experiment 2.

It follows at once that if \(\min_\theta|q_g|>0\), every soft equal-data rival contains \(D_m\). Indeed otherwise a path in the connected \(E_K\) from infinity to an interior point of \(D_m\setminus\bar K\) exposes an open true-wall arc disjoint from \(K\) on the incoming joint exterior. Strict containment in the other direction was already excluded in Experiment 2. A containing rival requires its own argument.

**What worked.** The high term generates an inward preimage of each exact starting value, including start marks of unfavorable high-mode phase. This is stronger than an outward displacement test. **Limit.** The uniform comparison in Experiment 2 is absolute, so a mark where the base conormal is extremely small needs separate treatment.

## 4. Allowing simple common zeros on a compact band

The same containment conclusion holds if every zero of the complex \(q_g(\theta;k,d)\) on the compact parameter set is simple in \(\theta\), meaning \(\partial_\theta q_g\ne0\) at every common zero. No condition is imposed on zeros of just one real quadrature.

For each fixed parameter the zero set is finite. Make disjoint short intervals about those zeros so that the projection of the angular derivative onto a fixed complex line is strictly monotone in the sense that the projected derivative has one strict sign throughout each interval. Away from these intervals \(|q_g|\) has a positive minimum. The same intervals and bounds persist for all parameters in a sufficiently small neighborhood, even if the complex zero itself disappears. By compactness finitely many such systems suffice and one common cutoff \(\gamma>0\) works. Physical \(C^1\) convergence ensures that the physical perturbed \(q_m\) has at most one common zero in each of these intervals.

If \(D_m\not\subseteq\bar K\), take an exposed connected component \(I\) of the true wall lying in \(E_K\), obtained by first entry from infinity. The common field agrees on a true exterior collar of every compact subarc of \(I\) by connectivity. Every point of \(I\) must satisfy \(|q_g|<\gamma\), by Experiment 3, so \(I\) is confined to a single one of the small intervals. Its two distinct endpoints must both be common zeros of \(q_m\). To see this, an endpoint is on \(\partial K\), and the analytic true wall gives local analytic continuation of the true field across itself. One-sided \(C^2\) graph regularity of \(K\) gives a connected local fluid half-box there. By unique continuation from the neighboring exposed collar the rival field equals the analytic true continuation throughout a smaller such half-box. If a real true conormal projection were nonzero at the endpoint, its zero set would locally be just the unique regular true wall. The rival wall, where this projection vanishes, would coincide with it in an entire smaller neighborhood, inconsistent with the adjacent free arc. This proves the endpoint assertion. Two endpoints contradict the one-zero-per-interval property and establish containment. The argument does not require the rival wall itself to be analytic.

**What worked.** A true-wall interval escaping a rival needs two common conormal zeros unless its entire boundary is freely exposed. Simple zeros permit detection from interior same-point returns on the complementary good arcs. **Limit.** Arbitrarily close splitting of a high-order common zero is not excluded by physical \(C^1\) convergence alone.

## 5. Localized strip comparison at arbitrary high-order conormal zeros

In fact no simple-zero assumption is necessary if \(P\) is chosen after the base chart and compact wave set. The resulting \(D_m\), for every sufficiently large \(m\), is contained in **every** sound-soft obstacle producing its one prescribed column, at each wave of the compact set separately. This strengthens strict-inner exclusion to rule out all crossing rivals that do not contain the truth. Here and in this conclusion the rival may have any admissible number of components. Possible larger containing rivals are separate.

There exists a finite \(p\ge0\) and \(c>0\) with \(\max_{0\le j\le p}|\partial_\theta^j q_g(\theta)|\ge c\) on the compact wall and wave set. For each point this follows from analyticity of the conormal and the fact that it cannot vanish identically for a nonzero traveling incidence; compactness gives the finite uniform choice. Fix any sequence of parameters, marks \(\theta_m\), and large \(m\). Put
\[
 b_m=\max_{0\le j\le p}T^j|\partial_\theta^j q_g(\theta_m)|,\qquad b_m\ge cT^p .
\]
Take \(P>p+C_0+2\), where \(C_0\) is the fixed finite loss in the physical estimate
\[
 \sup_{0\le s\le s_0}\|\partial_s(U_m-U_g)(s)\|_{\ell^1}
                                        \le C m^{C_0-P}.                       \tag{1}
\]
To see the rate, use the diffeomorphisms of Experiment 1, whose derivatives through any fixed order \(j\) differ from the identity by \(O(m^{j+1-P})\). On the fixed outer truncation the variational resolvent identity bounds the difference in \(H^1\) linearly in the size of the metric coefficient and forcing errors. Local flattened-chart elliptic estimates through a fixed higher order, with zero boundary traces on the true wall and smooth limiting coefficients and solution, bound the difference in \(C^2\) on the smaller collar by \(C m^{C_0-P}\) for a fixed \(C_0\). The physical fields on the collar are compared in the indicated log pullbacks. This needs only finitely many real derivatives, independently of \(p\).

Fix \(\eta>0\) small enough that \(6\eta(P-1)<1\), and use \(T'=(1+3\eta)T,\ L'=2T'\) for both strip solves in Experiments 1–2. Their coefficient bound \(M_m\) may now grow as \(O(m^{6\eta(P-1)}(\log m)^{2(1+3\eta)})\), still with \(T^2 M_m\to0\). In particular control extends beyond depth \((1+\eta)T\). To preserve the normalization \(b_m\) locally conjugate the difference \(U_m-U_g\) by
\[
 B(\theta)=\left({1-e^{-\alpha T}\over
           1-e^{-\alpha T+i(\theta-\theta_m)}}\right)^{p+3},\qquad
                     W=B(U_m-U_g),
\]
with \(\alpha\) a sufficiently large fixed number depending on \(p\). This holomorphic angular function has no zero and is bounded below in modulus on every real window \(|\theta-\theta_m|\le C T\), with a bound depending only on that fixed \(C,\alpha,p\).

Use the stronger mode norm \(\sum_n\sup_s e^{w(s)|n|}|\hat h_n(s)|\), separately on the outer and inward strips with widths as before using \(T'\). It is a product algebra. The finite potential has the bound \(M_m\) also in this norm. Write \(a=B'/B\); geometric summation gives
\[
 \|a\|\le C_p/(\alpha T),\qquad
            \|a'\|+\|a^2\|\le C_p/(\alpha T)^2
\]
for \(\alpha\) at least a fixed multiple of \(T'/T\). With the localizing factor one has
\[
                     \|BU_g\|\le C_{\alpha,p}T b_m .                            \tag{2}
\]
Here is a derivation that retains the power of \(T\). The base \(U_g/s\) is jointly analytic on a fixed wall collar, uniformly on compact wave sets. Its spatial derivatives of total order \(l\) at \((0,\theta_m)\) are linear combinations, with uniformly bounded coefficients, of \(\partial_\theta^j q_g(\theta_m),\ j\le l\); this follows by differentiating the equation and its zero Dirichlet data. Taylor expansion through \(p\) therefore gives, for \(|s|\le L'\) and complex angles \(\theta+i h\), \(|h|\le 3T'\),
\[
          |U_g(s,\theta+i h)|\le C|s|b_m
                    (1+\operatorname{dist}_{S^1}(\theta,\theta_m)/T)^p .
\]
The remainder near the mark is bounded by \(C(|s|+|h|+|\theta-\theta_m|)^{p+1}\), which is absorbed using \(b_m\ge c T^p\). Away from the base chart of the mark, boundedness of \(U_g/s\) suffices. On these same lines \(|B|\le C_{\alpha,p}(1+\operatorname{dist}_{S^1}(\theta,\theta_m)/T)^{-p-3}\). Their product thus has angular \(L^1\) norm \(O(T^2 b_m)\) even at height \(\pm 3T'\). Contour shift bounds each Fourier coefficient by \(C T^2b_m e^{-3T'|n|}\); summation with the required width proves (2), including the supremum in \(s\) before summation.

The conjugated equation, with primes denoting angular derivatives, is
\[
      (\Delta+V_m)W=
       2\partial_\theta(aW)-(a'+a^2)W-(V_m-V_g) B U_g .
\]
On the outer strip the Green inverse has norm \(O((L')^2)\), and the inverse with one angular derivative on its right has norm \(O(L')\): in addition to the earlier Green bound use \(|n|G_n(s,t)\le C e^{-|n||s-t|}\). Both estimates hold in the stronger mode norm. The Dirichlet values of \(W\) are zero at the true wall and of norm \(O(T m^{C_0-P})\) at \(L'\), since \(\|B\|_{\ell^1}=1\) on the real line. The \(W\)-dependent terms have operator bound \(C T^2M_m+C_p/\alpha+C_p/\alpha^2<1/2\) by choosing \(\alpha\), then \(m\). The inhomogeneous potential source costs \(O(T^2M_m\cdot T b_m)=o(T b_m)\). Thus \(\|W\|=o(T b_m)\). Its wall derivative satisfies \(\|\partial_s W(0)\|_{T'}=o(b_m)\). For the one-derivative source in this last claim integrate each mode before summing: the compensated kernel obeys \(\int_0^{L'}|n|e^{-|n|t/2}dt\le2\), costing \(O(\|aW\|)=o(b_m)\). The other Green derivative terms cost \(O(T)\) times their source bounds, and the top harmonic derivative costs \(O(m^{C_0-P})\).

In the inward Volterra problem estimate \(\sum_n\sup_r e^{(T'-r)|n|}|\hat W_n(-r)|/r\). The ordinary propagator has norm at most \(r-t\) with compensation of the width loss, and the propagator with one angular derivative has norm at most one. Consequently the homogeneous perturbation terms cost \(O(T^2 M_m+C_p/\alpha+C_p/\alpha^2)\) times this unknown norm. The external source costs \(O(T M_m \cdot T b_m)=o(b_m)\); the Cauchy derivative is \(o(b_m)\). This proves
\[
            \sup_{0<r\le (1+\eta)T,\;|\theta-\theta_m|\le C T}
              {|U_m(-r,\theta)-U_g(-r,\theta)|\over r b_m}\to0                \tag{3}
\]
for each fixed \(C\). All constants may depend on the bounded chart and compact parameter set, but not on the selected sequence of wall marks.

After passing to a subsequence the \(p+1\) normalized coefficients \(T^j\partial_\theta^j q_g(\theta_m)/b_m\) converge and at least one limit is nonzero. With \(x=(\theta-\theta_m)/T,\ y=-s/T\), the fields \(U_g/(Tb_m)\) converge locally to a nonzero complex harmonic polynomial, vanishing on \(y=0\). Indeed the scaled normal derivative converges there to the corresponding nonzero degree-\(\le p\) polynomial; the preceding Taylor recursion gives the harmonic polynomial with these Cauchy data. Terms beyond degree \(p+1\) vanish locally since \(b_m\ge cT^p\). Equivalently use compact analytic convergence of the rescaled base and uniqueness for the harmonic Cauchy data. By (3) the rescaled \(U_m\) has the same locally uniform limit throughout \(0\le y\le1+\eta\). Convergence is also \(C^1\) on smaller real windows up to the flat boundary: the rescaled real equation has potential \(T^2V_m=o(1)\) in \(L^\infty\); apply the interior or flat zero-Dirichlet \(W^{2,l}\) estimate with \(l>2\) to the difference with the limit. These estimates concern the pullback equation, including at critical points of the physical map.

**What worked.** The localized Wiener estimate compares the corrugated field to its correct polynomial scale even when \(q_g\) has a high-order common zero. **Limit of the simpler estimate.** A global absolute \(o(1)\) estimate on \(U_m/s-q_g\) can dominate the entire field at these marks and cannot give (3).

## 6. The sign region reaches a genuine nonzero same-point return

Argue by contradiction with arbitrarily large \(m\), a tested wave, and a non-containing rival \(K_m\). Expose a true-wall arc by the path from infinity as before and choose \(\theta_m\) in it with nonzero physical \(q_m\); open-arc boundary Cauchy uniqueness guarantees such a mark. After the subsequence of Experiment 5 choose a single real phase so that the limiting harmonic polynomial's projection \(H(x,y)\) is nontrivial and no projected \(q_m(\theta_m)\) is zero. Only countably many phases are excluded. A subsequence has a common starter sign, which we may take to be positive. Write \(h_m\) for this projected normalized field on \(y\ge0\).

Take a small fixed half-disk centered at \((0,0)\). Its semicircle can be chosen to cut the nodal set of \(H\) transversely with only simple zeros, including the two forced endpoints on the diameter. Indeed the first nonzero homogeneous harmonic term of \(H\) at the origin is a real multiple of \(\operatorname{Im}(x+iy)^l\) for some \(l\ge1\); its zeros on a semicircle are simple, and the small-radius normalized polynomial converges to that term in \(C^1\). Hence the finitely many positive semicircular arcs are stable under \(C^1\) convergence of \(h_m\), with exact endpoint zeros at \(y=0\).

The positive component of \(h_m\) starting immediately inside the selected mark must hit the open semicircle. Otherwise its portion in the half-disk has zero Dirichlet frontier, including the true diameter; its positive part on this component extended by zero belongs to \(H^1_0\) of the disk. This follows by truncating away from the zero level and density, or the usual nodal-domain restriction. The energy identity contradicts disk Poincaré since \(T^2\|V_m\|_\infty=o(1)\). At a semicircle hit the whole connected positive arc belongs to this component. Subsequence selection and the stable simple zeros therefore put a **fixed** point of a positive limiting arc in the starter component of \(h_m\) for all large \(m\).

The positive component of \(H\) through that fixed point can reach a point \((x_*,1)\) with strictly positive \(H\), by a compact positive path in \(0<y<1+\eta\). To verify this, consider its component in \(0<y<1\). If there is no reachable positive top point and the component is bounded, its entire frontier has zero value, contradicting the maximum principle. If unbounded horizontally, at all sufficiently large \(|x|\) the sign of \(H(x,y)/y\) is fixed for \(0\le y\le1\) separately on either end. This follows again from the highest homogeneous term \(\operatorname{Im}(x+iy)^d\), whose quotient has leading \(d x^{d-1}\) there. The corresponding vertical interval in the positive component reaches the desired top point. Uniform convergence along a compact path, and a small disk about its endpoint, carries the same connection to \(h_m\).

There is an exact inward twin of the *starting physical mark* inside this latter disk. In the fixed-point proof of Experiment 3 choose logarithm branch \(\operatorname{Log}\lambda+2\pi i j_m=:z_m\), with integer \(j_m\) chosen so that \(-\Im z_m/(mT)\to x_*\). Here \(|j_m|=O(\log m)\), \(\Re z_m\asymp\log m\). Use center \(z_m+\log z_m\) for the contraction disk. The same bounds on \(H(y)\) in that proof and the \(O(1/\log m)\) derivative yield a solution \(y_m=z_m+\log z_m+o(1)\). Its scaled coordinates satisfy
\[
            -{\Im y_m\over mT}\to x_*,\qquad {\Re y_m\over mT}\to1 ,
\]
and its physical image is exactly \(f_m(e^{i\theta_m})\). The previous positive path extends to this twin while retaining strict one-phase positivity after departure. Along the lifted path the hypothetical \(U_{K_m}\circ f_m\) coincides with the true pullback and cannot meet \(\partial K_m\), by Experiment 2. The physical endpoint is the same freely exposed true-wall point with zero rival value as at departure. This contradicts its strict positive value on the lift.

**What worked.** The sign-component exit argument avoids assuming a lower bound for the actual starter conormal, and the several nearby inverse branches sample an interval of possible scaled endpoints. The result applies to arbitrary compact parameter bands and an arbitrary smooth Jordan base after finite-Laurent approximation in any preassigned finite smooth norm. **Outstanding geometric direction.** The result forces containment of the perturbed reference by every rival. Ruling out a strictly larger rival is an exterior question and is not a consequence of the returning-sheet argument.

## 7. Adding stable exterior exclusion and choosing finite Laurent all-rival examples

Suppose a smooth simply connected reference \(D_*\) has the following exterior property for every wave in the specified compact positive band: the simultaneous zero set of its two physical real quadratures in \(E_{D_*}\) has no real analytic curve. Then absence of a proper **containing** same-column soft rival is stable for all \(C^2\)-sufficiently close smooth Jordan references \(D'\), on the same band. This claim is weaker than openness of the no-zero-curve property itself.

If it fails, take \(D_j'\to D_*\), a sequence of band waves converging to one band wave, and a proper containing rival \(K_j\). Every connected smooth component of a bounded planar solid with connected exterior is a filled Jordan component. One component contains \(D_j'\); if it is strictly larger, its excess over \(D_j'\) contains a bounded Dirichlet discrepancy with eigenvalue \(k_j^2\). If it shares the entire true wall, choose a distinct extra component instead, itself a Dirichlet room for \(U_{D_j'}\). Nested contact with the same exterior tangent half-space gives a shared component by the established planar contact theorem; alternatively the usual nonempty open discrepancy construction suffices for the area conclusion. Thus there is a Jordan component \(C_j\) of the rival such that \(|C_j\setminus D_j'|\ge v_0>0\) uniformly, by Faber–Krahn on that discrepancy. Its full boundary belongs to the zero set of the true wave wherever the boundary is in the physical true exterior. This uses that the rival contains \(D_j'\), so its entire connected exterior is a common physical exterior.

Choose a small fixed \(\delta>0\). The \(C^2\)-convergent Jordan walls have a common tubular radius and bounded length. Choose \(\delta\) so that the outer tubular band of thickness \(4\delta\) around every \(D_j'\) has area \(<v_0\) and the corresponding offset \(D_j'+\bar B_{3\delta}\) is still a Jordan solid. Then \(C_j\) has a point at distance \(>4\delta\) from \(D_j'\). A path from there to infinity in the connected exterior of the offset crosses \(\partial C_j\) at distance \(>3\delta\). If another point of the same Jordan wall is within \(\delta\) of \(D_j'\), keep a connected subarc from the distant point up to its first entry at distance \(2\delta\). This gives a continuum of diameter at least \(\delta\), wholly away from the true wall. Otherwise use the whole boundary, whose diameter is bounded below by the area lower bound. Every such continuum is in a common ball: at a radially outermost rival point outside a large ball the true incident modulus is one and its scattered field is uniformly smaller, by convergence of exterior data and the outgoing Green representation on a fixed enclosing circle. This contradicts the rival's zero wall there.

The chosen continua have a subsequential Hausdorff limit, connected and of positive diameter, staying a positive distance from \(D_*\). The physical fields converge uniformly on that compact free region, using common smooth chart convergence and local elliptic estimates. The limiting wave therefore vanishes on the whole continuum. A real analytic planar zero set of two real functions either has only isolated points locally or contains an analytic arc, by the local real analytic zero-set structure. This contradicts the assumption.

The earlier [all-wave exterior variation tests](all-waves-both-wall-types.md) provide smooth simply connected references with this exterior property arbitrarily close to any smooth simply connected shape in a prescribed finite smooth topology. Approximate such a reference by a truncated Laurent expansion \(g\) of its regular exterior Riemann map in a norm at least \(C^2\) and at least the prescribed norm, using smooth boundary regularity and rapid Fourier decay. Stay inside the just-proved neighborhood. Choose \(P\), then large \(m\) as in Experiments 5–6, with the resulting \(D_m\) still in that neighborhood. The returning-sheet argument forces every same-column rival to contain \(D_m\), and the exterior condition excludes all proper containing rivals. Therefore **finite Laurent-polynomial wall parametrizations identified among all admissible soft rivals by each individual wave of a preassigned compact positive band occur arbitrarily close to any smooth Jordan body in every fixed finite smooth norm**. The parameters and approximants are chosen before selecting the actual individual wave in the band.

**What worked.** Openness for a containing *obstacle* uses its positive discrepancy area and connected wall, so no uniform bound on rival curvature or component count is required. **Limit.** This conclusion selects a nearby Laurent shape; it does not identify the arbitrary original reference, nor does one finite degree here handle all unbounded positive frequencies simultaneously.

## 8. Finite unions of Laurent ovals

The geometric construction applies to any finite number of bounded smooth true components with connected total exterior. Each planar component is a filled Jordan solid. Use the ordinary exterior Riemann map of that individual component to approximate its boundary by a finite Laurent chart \(g_j\); these individual charts need cover only a sufficiently thin collar in the *joint* physical fluid. Their collars can be chosen disjoint. Append \(m^{-P}t^{-m}\) to every chart. All \(U_{m,j},q_{g,j}\) in the preceding proof now come from the true coupled scattering by the entire array, restricted and pulled back on the local chart. The actual common exterior is connected, so zero conormal on any whole component would force a zero total field, contradicting the incident plane. There is one common finite bound \(p\) on all local conormal orders on the compact wave set. The same truncated-domain physical stability gives (1) on all the actual collars simultaneously. All remaining strip, localization, sign and inverse-branch arguments refer to just one such collar. Any hypothetical failure of containment exposes at least one component arc, so Experiments 5–6 again imply containment.

For exterior stability with a proper containing rival, any nonempty bounded discrepancy has the uniform Dirichlet area lower bound already used. It lies inside one rival Jordan component, including the case where that component encloses several original ones. A fixed small uniform offset of the true union is a union of disjoint closed tubular Jordan offsets with connected complement. The continuum argument of Experiment 7 therefore remains unchanged. The prior smooth exterior genericity result applies to any fixed finite true component count. Consequently the arbitrary compact-band, all-soft-rival conclusion holds on a dense class of finite unions of finite Laurent-polynomial walls, near every such finite-component smooth reference in any prescribed finite smooth norm.

Without any exterior genericity choice, the corrugation of *each* fixed finite-Laurent base array from Experiments 5–6 is unique against every soft rival of area at most that of the corrugated array. Indeed containment of regular solids and a proper difference give a strictly positive area increase. In particular competitors of the same specified area are covered even for bases with exterior complex nodal curves.

**What worked.** Returning from an individual boundary only uses its local physical collar. Intercomponent scattering enters through the true coupled conormal and its stable physical derivatives, without a global uniformizing chart for the full exterior. **Limit.** The constructed parametrizations describe each component separately. This gives no single rational uniformizing map for the multiply connected exterior.

## 9. A local critical-point contradiction and strict buried rivals of unknown label

There is a shorter last step in Experiment 6. The real polynomial \(H\) there is nonconstant by its zero wall and nonzero Cauchy polynomial. On the reachable positive interval of \(y=1\) choose \(x_*\) with \(\nabla H(x_*,1)\ne0\). Otherwise its trace would be constant and its normal derivative zero on that entire interval, forcing a constant harmonic polynomial. The critical equation \(t f_m'(t)=0\) in the same coordinates is
\[
 e^y=\lambda H_1(y),\qquad
 H_1(y)=t_0 e^{-y/m}g'(t_0e^{-y/m})/a=1+O(|y|/m).
\]
Choose \(\operatorname{Log}\lambda+2\pi i j_m\) with scaled imaginary part as before and solve \(y=\operatorname{Log}\lambda+2\pi i j_m+\log H_1(y)\) by contraction on its unit disk. The resulting critical points approach \((x_*,1)\) in the scaled variables. By \(C^1\) convergence the parameter gradient of the reached phase there is nonzero. Its pullback from any free physical solution, however, has zero gradient at \(f_m'=0\). The positive path in the proof precludes a soft-wall contact, giving the same contradiction. This version needs no distinct-sheet theorem or closed projected path, and can take \(T=(P-1)\log m/m\) throughout Experiments 5–6 since the critical depth itself has no extra \(\log\log m/m\) term.

For a **strictly buried rival with arbitrary soft or hard labels**, one can instead use a favorable true-wall mark, uniformly for all waves of the compact band. Put \(J_q=\operatorname{Im}(\bar q_g q_g')\). It is nonzero somewhere on each true wall, for each wave. Otherwise on a nonzero conormal interval its phase is constant, so one real quadrature would have zero Dirichlet and Neumann data there and vanish throughout the connected true exterior, contrary to the traveling incident wave. Choose marks in fixed small arcs with \(|J_q|\) bounded below, using compactness.

On the slightly enlarged strips from Experiment 5 the unlocalized estimates of Experiments 1–2 give the additional uniform real derivative bounds, for \(0<r\le T\),
\[
  \partial_\theta[U_m(-r)/(-r)]-q_g'\to0,\qquad
                          \partial_s U_m(-r)-q_g\to0 .
\]
For the angular derivative use a reserved analytic width at least \(\eta T\) on the real inward range for the potential correction \(O(T^2M_m)\); the lost factor \(C/T\) leaves \(T M_m=o(1)\) by the choice of \(\eta\). For the harmonic part use ordinary \(\ell^1\) convergence of the physical \(a_m'\) to \(q_g'\), available from higher finite real smoothness. For the radial derivative the free propagator \(\cosh(r|D|)\) has the compensated width norm at most one; the integrated potential correction costs \(O(T^2M_m)\) since \(U=O(r)\). Its top harmonic multiplier \(\cosh(r|n|)|n|L'/\sinh(|n|L')\) is uniformly bounded and tends to one on each finite set. This proves both bounds and therefore
\[
  (-r)^{-1}\operatorname{Im}(\overline{\partial_s U_m}\,\partial_\theta U_m)
                                        \longrightarrow J_q
\]
uniformly on the real inward band. In a favorable mark arc the lifted field itself is nonzero and the two real gradients are linearly independent after departure. Reach a nearby critical point at this same mark by the preceding formula (if using the shortened \(T\), retain the slightly enlarged real range to cover the \(O(1/m)\) endpoint shift). A first soft-wall contact is incompatible with field nonvanishing. At a first smooth hard-wall contact both physical real gradients are tangent to the same one-dimensional wall, so the parameter determinant must vanish by the chain rule and one-sided regularity. A free critical point itself is inconsistent with the same nonzero determinant. This excludes every strictly buried rival of unknown componentwise labels against the corrugated soft reference, independently of rival shape.

Furthermore if all zeros of the real scalar \(J_q\) are simple on the wave set, every equal-data mixed rival must contain the truth. The self-return or critical path excludes any exposed mark outside the small \(J_q\)-zero intervals. At any endpoint of an exposed arc one must have \(J_{q_m}=0\). At a soft rival wall this follows from Experiment 4; at a hard rival wall the gradient determinant of the local analytic true field vanishes on that wall. Since \(U_m/s=q_m+O(s)\), the determinant in parameter coordinates is \(s J_{q_m}+O(s^2)\). When \(J_{q_m}\ne0\), its only local zero set is the true wall itself. The hard rival would have to coincide with the true soft wall locally, contradicting both Cauchy data for the nontrivial wave. Physical \(C^2\) convergence of \(q_m\) gives the one-zero-per-interval property of Experiment 4 and completes the argument.

**What worked.** At a critical point a nonzero measured parameter derivative itself rules out continuation on a physically free sheet. At a hard wall, two independent real gradients supply the corresponding local obstruction. **Limit.** The arbitrary-mark harmonic positivity argument gives a path avoiding scalar zeros. It does not in general give a path avoiding every zero of the gradient determinant. Thus the unconditional mixed-label result here is the strictly buried one.
