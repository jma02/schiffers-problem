# Planar variable-width shells with one-wave discrimination up to almost twice the first transverse frequency

Fix any smooth simple closed planar curve \(\Gamma=\partial K_0\) with its arclength \(s\). Prescribe \(V_0>0\), any \(V_0<E_*<4V_0\), and any finite envelope constant \(\beta>0\). One can design a fixed positive smooth profile \(h\), \(\max h=\pi/\sqrt{V_0}\), such that for all sufficiently small \(\epsilon>0\), **every** pair of admissible sound-soft solids in the two independent material sandwiches
\[
 K_{-\beta\epsilon^2}\subset K\subset K_{+\beta\epsilon^2},\qquad
 K_{\epsilon h-\beta\epsilon^2}\subset D\subset K_{\epsilon h+\beta\epsilon^2}
\]
has different far fields for **every** one incident traveling plane wave at every \(0<k\le\sqrt{E_*}/\epsilon\). Here \(K_f\) denotes the filled normal offset of \(K_0\). The actual compared walls may have arbitrarily high curvature or additional components. The reference curve can be nonconvex and nonsymmetric. When the reference is analytic, actual analytic outer walls fit the prescribed sandwich by approximating the smooth \(h\) uniformly to \(o(\epsilon)\) with periodic analytic height profiles. Thus the result includes genuinely analytic examples.

There are order \(1/\epsilon\), rather than a bounded number, of actual shell Dirichlet eigenvalues below the top of this interval. Every one of them is simple. This improves on the first-eigenvalue restriction by a fixed factor in frequency as close to two as prescribed. The range stays below the second *transverse* cutoff; longitudinal eigenvalues are permitted throughout.

## 1. Design a quadratic well on the allowed part of the arclength circle

Choose \(E_*<E_b<4V_0\). Set \(V_{\rm cap}=5V_0\). Fix a smooth even function \(f:\mathbb R\to[0,V_{\rm cap}-V_0]\) that equals \(x^2\) on \(|x|\le T_1\), is nondecreasing on the positive axis and is constant with value \(V_{\rm cap}-V_0\) for \(|x|\ge T_2>T_1\). Choose \(T_1\) with \(E_b<V_0+T_1^2<V_{\rm cap}\), and leave a fixed positive gap in the first inequality. On an arclength coordinate centered at any one point, choose
\[
    V(s)=V_0+f(\gamma s),\qquad h(s)=\pi/\sqrt{V(s)} .
\]
Make \(\gamma\) large enough that the constant portion glues smoothly around the circle. Let \(H=\pi/\sqrt{V_0}\), \(h_{\min}=\pi/\sqrt{V_{\rm cap}}\), and \(\kappa_*=\|\kappa_\Gamma\|_\infty\). An ample additional design condition is
\[
       \gamma>2+C_*,\qquad
       C_* = 4H\kappa_*\, (4V_0)+6\beta\pi^2/h_{\min}^3 .
\]
All these choices are independent of \(\epsilon\). Derivatives of the chosen profile can grow with \(\gamma\); this affects only the threshold for sufficiently small \(\epsilon\).

## 2. The scaled shell and its first transverse sine

Use the inner and outer smooth comparison shells from [the normal-coordinate comparison](soft-widest-layer-high-frequency-discrimination.md). In either envelope let \(t=t_0+\epsilon h_\epsilon(s)y,\ 0<y<1\), with \(t_0=O(\epsilon^2)\) constant and \(h_\epsilon=h\pm2\beta\epsilon\). After the two unitary density changes in that note the scaled form \(\widehat Q=\epsilon^2 Q\) is
\[
 \int h_\epsilon^{-2}|w_y|^2
  +\epsilon^2\int C_\epsilon(s,y)
       |w_s-b_\epsilon(s)(yw_y+w/2)-c_\epsilon(s,y)w|^2
  +\epsilon^2\int W_\epsilon(s,y)|w|^2 .
\]
Here \(C_\epsilon=(1+\kappa_\Gamma(s)(t_0+\epsilon h_\epsilon(s)y))^{-2}\), \(b_\epsilon=h_\epsilon'/h_\epsilon\). The coefficient \(c_\epsilon\) comes from the fixed-height tangential derivative of the Jacobian, and \(W_\epsilon\) from its normal derivatives. All coefficients and the finitely many \(s\)-derivatives used below are uniformly bounded for this fixed construction. Crucially \(\|C_\epsilon-1\|\le (2H\kappa_*+o(1))\epsilon\).

Let \(e(y)=\sqrt 2\sin\pi y\) and write \(w=u(s)e(y)+v(s,y)\), \(v(s,\cdot)\perp e\) at each \(s\). Define
\[
 \|u\|_+^2=\|u\|^2+\|\epsilon u'\|^2,\qquad
 \|v\|_+^2=\|v\|^2+\|v_y\|^2+\|\epsilon v_s\|^2 .
\]
The off-diagonal form satisfies \(|\widehat Q(ue,v)|\le C\epsilon\|u\|_+\|v\|_+\). The transverse kinetic cross term vanishes by sine orthogonality. The pure \(s\)-derivative cross term with \(C_\epsilon=1\) also vanishes since differentiating \(\int e v=0\) gives \(\int e v_s=0\). Its remainder costs \(\|C_\epsilon-1\|=O(\epsilon)\). Any other cross term has at most one unscaled \(s\)-derivative and the prefactor \(\epsilon^2\), giving the same bound.

For \(E\le E_b\), \(\widehat Q(v)-E\|v\|^2\ge c\|v\|_+^2\) uniformly for small \(\epsilon\). Indeed the transverse sine cutoff is \(4\min_s\pi^2/h_\epsilon^2=4V_0+O(\epsilon)>E_b\), so a fixed fraction of the transverse energy can be reserved to control \(\|v_y\|^2+\|v\|^2\). Half of the tangent derivative square controls a multiple of \(\|\epsilon v_s\|^2\) up to \(O(\epsilon^2)(\|v_y\|^2+\|v\|^2)\). Completing the cross-term square now gives
\[
 \widehat Q(w)-E\|w\|^2
 \ge Q_P(u)-E\|u\|^2-C\epsilon^2\|u\|_+^2
                      +\tfrac c2\|v\|_+^2,\qquad Q_P(u)=\widehat Q(ue).
\]
The scalar form is exactly \(\int a_\epsilon\epsilon^2|u'|^2+
(\pi^2/h_\epsilon^2+\epsilon^2 W_\epsilon^P)|u|^2\) with \(a_\epsilon=\int e^2 C_\epsilon\,dy\) and \(W_\epsilon^P\) uniformly bounded: integrate its real \(u'\bar u+\bar u'u\) term by parts on the circle. In particular \(Q_P(u)\ge c_1\|\epsilon u'\|^2-C_1\|u\|^2\). On a negative subspace of the right-hand scalar form the \(O(\epsilon^2)\|u\|_+^2\) error is thus \(O(\epsilon^2)\|u\|^2\). Orthogonal projection is injective on every negative subspace of the full form. Conversely the subspace \(v=0\) realizes \(Q_P\) exactly. Min–max therefore brackets the full strict count \(N_{\widehat Q}(E)\) between \(N_P(E)\) and \(N_P(E+C\epsilon^2)\) for these energies, with constants independent of the number of eigenvalues below \(E\).

## 3. Uniform comparison to the whole-line oscillator

Compare \(Q_P\) to \(H_\circ=-\epsilon^2\partial_s^2+V(s)\) on the fixed circle. The potential difference satisfies \(\|\pi^2/h_\epsilon^2-V\|_\infty\le(4\beta\pi^2/h_{\min}^3+o(1))\epsilon\). The kinetic coefficient differs from one by at most \((2H\kappa_*+o(1))\epsilon\). On any negative subspace below \(E_b\) of either scalar operator the bare \(\|\epsilon u'\|^2/\|u\|^2\) is at most \(E_b+o(1)\), since the potentials are positive and the kinetic coefficient tends uniformly to one. Min–max compares their counts after shifting \(E\) by at most \(C_*\epsilon+O(\epsilon^2)\), using the strict slack in the chosen constant. The comparison only needs energies below a fixed interior margin of \(E_b\), in particular a whole neighborhood of \([0,E_*]\).

Finally compare \(H_\circ\) with \(H_{\mathbb R}=-\epsilon^2\partial_s^2+V_0+\gamma^2s^2\) on the full line. Pick real smooth cutoffs \(\chi^2+\zeta^2=1\) on both spaces, with \(\chi\) compactly supported inside the common quadratic region and \(\zeta\) supported where both potentials exceed \(E_b+\delta\) for some \(\delta>0\). The same \(\chi\) is used on both spaces. For every \(E\le E_b\), IMS localization shows that multiplication by \(\chi\) maps a negative subspace below \(E-C\epsilon^2\) for either operator injectively to a negative subspace below \(E\) of the other. Indeed the complementary form on \(\zeta u\) is at least \((E_b+\delta)\|\zeta u\|^2\) and the partition error is bounded by \(C\epsilon^2\|u\|^2\). Extending \(\chi u\) by zero transfers its form exactly. Thus the two counts differ only by a threshold shift \(C\epsilon^2\); there is no factor growing with the number of modes.

The whole-line levels are exactly \(V_0+(2j-1)\gamma\epsilon\), of spacing \(2\gamma\epsilon\). The comparisons, including Dirichlet domain monotonicity for every actual material sandwich, put its \(j\)-th scaled shell level within \((C_*+1)\epsilon\) of that oscillator level across a neighborhood of the full interval \([0,E_*]\). More precisely this follows by applying both counting inequalities to thresholds immediately below and above the stated endpoints; indices just outside \(E_*\) are covered by \(E_b-E_*>0\). Adjacent enclosures are disjoint. Consequently every eigenvalue below \(E_*\) has multiplicity one and the count is \((E_*-V_0)/(2\gamma\epsilon)+O(1)\). The two real quadratures of a single traveling wave would instead give multiplicity at least two on any equal-data shell, proving the claim.

**What worked.** The coupling of the first height sine to higher sines contributes only \(O(\epsilon^2)\) in scaled energy. A deliberately steep well then separates consecutive physical levels by more than the \(O(\epsilon)\) effects of curvature and arbitrary material-envelope perturbations, all the way through a fixed relative band.

**Limit.** The design uses a one-dimensional longitudinal interval with an exact quadratic region. At the next transverse threshold the higher-sine coercivity used in the reduction is lost. The claim does not extend the same cutoff to arbitrary width profiles, arbitrary smaller solids outside the sandwiches, or higher-dimensional tangential wells.
