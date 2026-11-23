# Ruling out every buried rival of a high-degree perturbation of a planar hard wall

Fix a regular Laurent exterior chart \(g(t)=at+b_0+\sum_{\ell=1}^p b_\ell t^{-\ell}\) of a sound-hard planar Jordan solid, and a compact positive frequency interval \(I\). For \(m>p\) define
\[
 f_m(t)=g(t)+\epsilon_m t^{-m},\qquad \epsilon_m=m^{-P},\qquad P>8.
\]
For every sufficiently large \(m\), each single \(k\in I\) and incident plane direction distinguishes this rounded analytic solid \(D_m\) from **every admissible different rival contained in \(D_m\)**, including componentwise hard/soft rivals. The rival may be disconnected or arbitrarily close to the true wall. Taking \(P\) arbitrarily large and first approximating the exterior Riemann map in the requested finite smooth norms gives this buried-rival property near any smooth hard Jordan solid. The proof does not require convexity. Exterior uniqueness for candidates which protrude is an additional step.

The same local proof treats a changed true hard component of a separated finite array whenever its original \(j_H\) is nonzero somewhere for the given wave. Regularity, univalence and shape convergence of the charts are as in [the soft perturbation theorem](soft-analytic-approximants-all-rivals.md). The crucial hard effect is an oscillatory term which remains of order one at the critical depth. Its zeros in angle rule out rival hard walls.

## 1. Uniform Fourier estimates up to the critical radius

Set \(h_m=m\epsilon_m\), \(A(t)=tg'(t)\), and \(T_m=m^{-1}\log(C/h_m)\). Choose the fixed \(C>4\sup_{|s|\le s_0,\theta}|A(e^{s+i\theta})|\) on a fixed small conformal collar, also \(C>4\). In physical exterior coordinates \(t=e^{s+i\theta}\) the total field solves
\[
 U_{ss}+U_{\theta\theta}+V_m U=0,\quad U_s(0,\theta)=0,\qquad
 V_m(s,\theta)=k^2|A(e^{s+i\theta})-h_m e^{-ms-im\theta}|^2 .
\]
Let \(b(\theta)\) denote the trace of the undeformed true total field. Trace convergence \(b_m:=U_m(0,\cdot)\to b\) in \(C^4\) and uniform compact-collar boundedness hold by physical domain perturbation, uniformly on \(I\times S^1\). One can use a fixed enclosing sphere outgoing DtN, collar diffeomorphisms, resolvent continuity, and then local boundary estimates. In a multiple-component array the physical solution is that of the entire array and all estimates are confined to a free outer collar of the component in question.

For Fourier coefficients let \(\|w\|_\sigma=\sum_n e^{\sigma|n|}|w_n|\). The wall values obey
\[
        \sum_n(1+n^2)e^{T_m|n|}|(b_m)_n|\le C_1.                    \tag{1}
\]
To prove this, even-reflect the physical solution and potential across zero on a fixed interval \([-L,L]\). The reflected potential has a uniformly bounded sum, over Fourier indices, of the suprema of its coefficients multiplied by \(e^{T_m|n|}\). Its old modes remain bounded, the two groups near \(\pm m\) carry \(h_m e^{-m|s|}\), and the remaining new term is angularly constant. The true boundary condition gives a weak reflected equation.

For completeness set \(w(s)=\min(T_m,(L-|s|)/2)\) and estimate the Fourier interval Green kernel for \(-\partial_s^2+n^2\) by \(e^{-|n||s-v|}/(2|n|)\) for \(n\ne0\). Truncating the exponents at \(\min(|n|,N)\), the transfer of a weighted convolution costs \(e^{|n||s-v|/2}\) and the weighted absolute potential coefficients just bounded. Thus the weighted high modes are bounded by the homogeneous endpoint term \(O(e^{-|n|(L-|s|)/2})\) plus \(C n^{-2}\) times the supremum of all weighted coefficients. Low modes and endpoint data are uniformly bounded by the physical sup. Choose a high-mode cutoff absorbing the \(n^{-2}\) factor, and then let \(N\) increase. On \(|s|\le L/2\) this yields \(\sup_s e^{T_m|n|}|U_{m,n}(s)|\le C/(1+n^2)\). Consequently \(F=V_m U_m\) has a bounded \(\sum_n\sup_{|s|\le L/2}e^{T_m|n|}|F_n(s)|\), by convolution of the two summable majorants. Apply the same Green representation on \([-L/2,L/2]\) at \(s=0\). Its kernel integrates to at most \(1/n^2\); homogeneous endpoint contributions are exponentially small in \(|n|\). Summation gives (1).

Now let \(Y_m(u,\theta)=U_m(-u,\theta)\) for \(0\le u\le T_m\). In angular norm of width \(T_m-u\), the inward potential is uniformly bounded. Its mixed terms have size at most \(C h_m e^{mu}e^{m(T_m-u)}=O(1)\), and the square term \(h_m^2e^{2mu}\) stays bounded. The free Cauchy evolution from \(b_m\) is \(\cosh(|n|u)(b_m)_n\). The Duhamel kernel acting on the potential forcing is \(-\sinh(|n|(u-v))/|n|\); in decreasing weight its norm is at most \(u-v\). Thus the inward solution exists by contraction for large \(m\) and differs from its free evolution by \(O(T_m^2)\) in that norm. It agrees with the physical field by matching the two Cauchy data. Write \(A(\theta)=A(e^{i\theta})\). Uniformly for \(0<u\le T_m\) and all \(\theta,k,d\),
\[
\begin{split}
     Y_m&=b+o(1),\qquad (Y_m)_\theta=b'+o(1),\\
 \frac{(Y_m)_u}{u}
   &=-b''-k^2\left[|A(\theta)|^2-
         \operatorname{Re}\{\overline{A(\theta)}h_m e^{mu-im\theta}\}\right]b+o(1).
                                                                    \tag{2}
\end{split}
\]
Here are details of the surviving term. In the varying weighted norm \(Y_m-b\to0\): use (1) to bound the wall tail after free evolution by \(C/N^2\) beyond \(N\), then pass to the low modes. The base trace \(b\) has a fixed positive exponential Fourier width on this compact wave family. This follows from the same reflected finite-band Green estimate on a fixed smaller collar and lower weight. The angular derivative has free tail \(C/N\), and differentiating the Duhamel kernel tangentially costs at most \(1\) after the exponential weight transfer. This gives the first line of (2). For the free \(u\)-derivative divided by \(u\) use multiplier \(n^2\sinh(|n|u)/(|n|u)\). The terms with \(|n|u>M\) have summed size at most \(C/M\) by (1). For \(|n|u\le M\) its multiplier divided by \(n^2\) is bounded in terms of \(M\), so the unweighted \(n^2\)-tails are uniformly small by physical \(C^4\) convergence. After low-mode convergence the free limit is \(-b''\).

In the differentiated Duhamel average the kernel is \(-u^{-1}\cosh(|n|(u-v))\). Replacing \(Y_m(v)\) by \(b\) in the source costs \(o(1)\) after integrating, by weighted convergence. The old term in \(V_m\) tends to \(k^2|A|^2b\) with the negative kernel sign. The new angularly constant \(h_m^2e^{2mv}\) averages to \(o(1)\), splitting \(mu\) bounded and \(mu\to\infty\). On each mixed term replace its fixed smooth factor \(A(e^{-v+i\theta})\) or its conjugate by the corresponding value at \(v=0\). This costs \(O(T_m)\) in the weighted estimate. For each fixed Fourier mode \(l\) of that factor times \(b\), replacing \(\cosh(|\pm m+l|(u-v))\) by \(\cosh(m(u-v))\) after extracting the oscillation costs \(O_l(T_m)e^{m(u-v)}\). The tails in \(l\) are uniformly negligible by the base trace's fixed exponential weight. The scalar multiplier is
\[
 \frac{h_m}{u}\int_0^u e^{mv}\cosh(m(u-v))\,dv
 =h_m e^{mu}\left({1\over2}+\frac{1-e^{-2mu}}{4mu}\right).
\]
The last summand is \(o(1)\) uniformly by splitting at large fixed \(mu\) and using \(h_m e^{mT_m}=C\). The two conjugate metric terms, multiplying the same possibly complex \(b\), give exactly the real oscillation in (2). The estimate for the old and angularly constant sources can equivalently be justified first on finitely many modes of \(b\), then with its weighted tail.

**Outcome.** Unlike the soft conormal problem, uniform convergence of \(Y_u/u\) to the undeformed second normal derivative generally fails on this critical strip. Formula (2) gives its leading oscillatory correction explicitly.

## 2. A forced gradient trajectory reaches a longitude where the oscillation vanishes

In physical arclength \(\sigma\) on the old true boundary with trace \(B\), define
\[
 j_H=k^2\operatorname{Im}(\overline B\,B_\sigma)-
                \operatorname{Im}(\overline{B_\sigma}B_{\sigma\sigma}).
\]
For a single hard component \(j_H\) is nonzero somewhere for every plane wave, by the measured outgoing tensor: its integral against \(\operatorname{sym}(\nu\otimes\tau)\) has opposite strict signs in the incidence and transverse directions. The sign follows from the nonzero radiating scattering amplitude and its analyticity in observation angle. [Hard tensor proof](hard-planar-one-wave-shape-differential.md) · [Independent tensor audit](hard-planar-outgoing-tensor-audit.md).

The Jacobian coefficient \(\operatorname{Im}(\overline {b'}[-b''-k^2|A|^2 b])\) equals \(|A|^3j_H\). On an interval containing a mark where this coefficient is bounded away from zero, arrange also \(|b|>c>0\), and \(\partial_\theta\operatorname{Re}(\xi b)>c\) for some fixed \(|\xi|=1\). This is possible since \(j_H\ne0\) forces \(b'\ne0\), and zeros of \(b\) there are isolated. Shrink the interval and use compactness to obtain finitely many choices of intervals, strict constants and centered subintervals uniformly over \(I\times S^1\).

Roots of \(f'_m(t)=0\) have arguments forming an \(O(1/m)\)-net near the unit circle, with depths \(u_*=-\log|t_*|>0\) obeying \(h_m e^{m u_*}=|A(t_*)|<C/4\). For instance solve \((m+1)\log t=\log h_m-\log g'(t)+2\pi i j\), where \(g'\) has an analytic logarithm on a collar since its exterior winding is zero. The fixed-point map has derivative \(O(1/m)\) on logarithmic disks of radius \(O(1/m)\) about the proposed centers. Choose such a critical longitude in the middle of one of the selected intervals.

Suppose a strictly buried equal-data \(K\) exists. Follow the radius at that longitude from the true wall inward to \(t_*\). While in rival fluid, the composition of the actual rival field with the polynomial map agrees with \(Y_m\) by continuation from the common exterior. It is real analytic even at any critical point in fluid, with zero differential there. Therefore the radial path would have to hit a rival wall first: \((Y_m)_\theta\) is bounded away from zero, also at its target critical point. At any first wall hit \(0<u_0\le u_*\), the rival field and its first derivatives extend continuously from its own fluid. If the map were critical there, the one-sided chain rule contradicts the same tangential derivative bound. A soft first hit is impossible by \(|Y_m|>c/2\).

At a regular hard first hit, lift its \(C^2\) wall locally to the parameter plane. On the lifted side the two gradients of \(Y_m\) are tangent to the lifted wall, by conformality. In particular the wall is a graph tangent to the analytic gradient of \(w=\operatorname{Re}(\xi Y_m)\). Its equation in the \((\theta,u)\) cylinder and its slope estimate are
\[
              {du\over d\theta}={w_u\over w_\theta},\qquad
              \left|{du\over d\theta}\right|\le C_2 u,              \tag{3}
\]
by (2). Follow this graph in increasing angle by up to \(4\pi/m\). It stays at positive depth and below \(u_0e^{4\pi C_2/m}\le T_m\): the change in \(mu\) is \(O(T_m)\), whereas \(m(T_m-u_*)\ge\log 4\). It stays in the selected interval. The lifted hard wall can be continued for this whole interval while agreeing with the same analytic field on its fluid side. Indeed at any prospective endpoint of the continuation its physical image is on that compact rival component. If the map is regular, the inverse chart and the \(C^2\) wall continue this graph and the same one-sided germ, by identity on overlaps. If the map is critical, continuity of the physical fluid gradient near its own wall and the vanishing differential of \(f_m\) force \((Y_m)_\theta=0\) at that endpoint, again impossible. This argument accommodates self-intersections of the physical projection of a parameter path.

Within this angular travel a longitude satisfies \(\operatorname{Re}(\overline{A(\theta)}e^{-im\theta})=0\), since the derivative of the argument of the fixed nonzero \(A\) is bounded. At that longitude (2) gives
\[
  \frac{\operatorname{Im}(\overline{(Y_m)_\theta}(Y_m)_u)}{u}
       = |A|^3j_H+o(1)\ne0 .
\]
But both real gradients are tangent to one hard wall there and have zero determinant. This contradiction excludes the first hit. It therefore excludes every strictly buried rival.

**Outcome.** Any lifted hard wall that could obstruct the short radial continuation must persist tangentially far enough to meet a longitude which contradicts the rank-one condition. Pointwise positivity of the ordinary Jacobian on the entire radial segment is unnecessary. The nonvanishing of the base tensor is global over a single component. In multiple-component arrays the tensor identity alone does not guarantee this separately for every component.

## 3. Contact with an analytic hard wall under closed containment

At a same-side contact the true analytic boundary and field have a conformal coordinate neighborhood \((x,s)\) with the true wall \(s=0\), and a two-sided analytic extension of the true field with zero \(s\)-derivative there. The rival fluid has a connected half-chart at its wall. In a smaller such chart the native rival field agrees with the true continuation from their common exterior open subset. Write the tangent rival wall as \(s=h(x)\), \(h(0)=h'(0)=0\).

A hard rival wall is tangent to the gradients of all real quadratures. If any such gradient at contact is nonzero, its integral-curve uniqueness gives \(h=0\) locally. Otherwise choose a nontrivial real quadrature \(v\) vanishing at contact; global independence of both quadratures follows from the traveling incident plane at infinity. Its first nonzero Taylor homogeneous term is \(a\operatorname{Re}(x+is)^\ell\), \(a\ne0,\ell\ge2\): the leading homogeneous term is harmonic, and zero \(s\)-derivative on the real line excludes its sine part. The analytic derivative \(v_s\) is divisible by \(s\). Along every \(h=o(x)\) the expansions yield \(v_x(x,h)=a\ell x^{\ell-1}(1+o(1))\) and \(v_s(x,h)/h=-a\ell(\ell-1)x^{\ell-2}(1+o(1))\) for \(h\ne0\). On the positive half-axis a nonzero solution of \(h'=v_s/v_x\) therefore satisfies \((\log|h|)'\le-(\ell-1)/(2x)\), inconsistent with \(h\to0\). Away from \(x=0\) zeros cannot start a nonzero solution by regular uniqueness of this same ODE. The negative half-axis follows by reflection. Thus contact is relatively open as well as closed along the true wall.

If the touching rival component is soft, the full field has zero trace on \(s=h(x)\) and in particular \(U(0)=0\). A nontrivial real quadrature has a leading Neumann harmonic \(a\operatorname{Re}(x+is)^\ell\), now with \(\ell\ge1\). Along the tangent graph it equals \(a x^\ell(1+o(1))\), contradicting the soft trace. Thus touching implies a shared hard Jordan wall and entire filled component. A connected true solid contained around the rival leaves no room for any further disjoint rival components once the two filled boundaries coincide. Combining this with Section 2 proves the stated closed-containment result.
