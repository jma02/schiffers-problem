# A measured wall derivative gives a lower bound for the frequency slope

Let \(K\) be a sound-soft solid giving the same full far field as a larger solid \(W\) for one traveling plane wave at \(k>0\). For strict nesting \(K\Subset W^\circ\), take \(W^\circ\) connected with compact \(C^2\) boundary and let \(K\) be regular closed, with connected exterior and the variational Dirichlet condition. Both obstacles are bounded. The restriction of the inner obstacle's real field \(u=\Re(aU_K)\) to \(\Omega=W^\circ\setminus K\) is a Dirichlet eigenfunction at \(k^2\). Its conormal on the outer boundary equals that of the known exterior field. The frequency slope of a nested pair already measures the positive shell mass, by Green's formula. The estimate below bounds that mass from the slopes of the *spatial* pressure at supporting walls, without knowing the inner obstacle or its clearance. It also supplies a test at the original frequency for a bounded native chamber. [Frequency flux identity](../nested-delays.md) · [Two real clock slopes](../../Schiffer_Ansh/scratchpad/nested-soft-double-flux.md) · [Earlier integrated conormal and hidden-energy bounds](../radiation-of-the-nodal-set-in-a-nested-shell.md)

## Normal derivative of the half-space heat kernel

More generally let \(\Omega\) be any bounded open set supporting a real Dirichlet eigenfunction \(u\) at \(k^2\). Write \(u_\pm=(\pm u)_+\), extended by zero elsewhere. Suppose \(\Omega\subset H=\{(z-p)\cdot e>0\}\), with \(|e|=1\). Suppose \(p+he\in\Omega\) for small positive \(h\), \(u(p)=0\), and \(u(p+he)/h\to q\). These last assumptions hold at a smooth supporting wall with a free inner collar. For every \(t>0\),
\[
 e^{-k^2t}(\pm q)_+
 \ \le\int_H P_{p,e,t}(z)u_\pm(z)\,dz,\qquad
 P_{p,e,t}(z)=\frac{(z-p)\cdot e}{t(4\pi t)^{n/2}}
                         \exp\!\left(-\frac{|z-p|^2}{4t}\right).          \tag{1}
\]
Indeed the positive Dirichlet heat semigroup on \(\Omega\) gives
\(e^{-k^2t}u_\pm\le e^{t\Delta_\Omega}u_\pm\), by applying its positivity to \(u=u_+-u_-\). Domain monotonicity bounds the right side by the heat semigroup on \(H\). The reflected Gaussian formula has zero value at \(p\) and inward derivative \(P_{p,e,t}\). Divide by \(h\) and pass to the limit; the Gaussian derivatives converge in \(L^2(H)\). No regularity elsewhere on \(\partial\Omega\) is required. At an interior sampling point \(x\in\Omega\) the same argument uses the half-space kernel \(G_H(t;x,z)\) and the reading \(u_\pm(x)\), without a limiting step.

Since \(\|P_{p,e,t}\|_{L^2(H)}^2=(8\pi t)^{-n/2}/(2t)\), the same clock obeys
\[
 \int_\Omega u^2\ \ge\
 c_n k^{-n-2}
 \left[\sup_{p}(q(p))_+^2+\sup_p(-q(p))_+^2\right],\qquad
 c_n=\frac{n+2}{2e}\left(\frac{2\pi(n+2)}e\right)^{n/2}.               \tag{2}
\]
Each supremum can use a different supporting point and inward normal. Optimize \(2t(8\pi t)^{n/2}e^{-2k^2t}\) at \(t=(n+2)/(4k^2)\) and add the bounds for the two disjoint sign parts. More than two readings can be combined by weighting (1) before Cauchy--Schwarz, as below.

In particular, for any finite collection of supporting points with mutual distances at least \(1/k\),
\[
        \int_\Omega u^2\ge c'_n k^{-n-2}\sum_i |q(p_i)|^2 .             \tag{2a}
\]
To see this use \(t=k^{-2}\) and rescale to \(k=1\). Each extended kernel \(P_i\) is bounded by \(C_n e^{-|z-p_i|^2/8}\); its integral against \(P_j\) is at most \(C'_n e^{-|p_i-p_j|^2/16}\). Disjoint balls of radius \(1/2\) about the centers give a uniform bound on the row sums of this Gram matrix. The \(L^2\)-to-\(\ell^2\) norm of the kernel evaluations is therefore bounded independently of the number of points and their inward normals. Apply it to both sign parts in (1), then undo the scaling. This permits the data from many distant parts of a large wall to contribute to the same mass floor.

For the nested pair the \(q\)'s in (2) are \(\partial_e\Re(aU_W)\), evaluated from the exterior. Every \(C^2\) bounded outer solid has a relatively open patch of globally supporting points. At a farthest point from an interior center, its enclosing sphere bounds the wall from outside and has strictly positive principal curvatures. In local tangent coordinates the wall is therefore strictly convex there and on a smaller patch. The original supporting plane meets the enclosing ball only at that point. Compactness keeps points outside the graph box strictly behind the nearby supporting planes. On any such open patch the two real conormals span both clock directions: a real phase with identically zero conormal would have zero Cauchy data there and vanish throughout the exterior, contrary to the traveling incidence. Thus two points on the patch give independent complex conormals as real vectors. For \(|a|=1\), the right side of (2) has a strictly positive minimum depending only on \(W,k,d\). It lower-bounds the *smaller* eigenvalue of the Gram matrix of the two shell quadratures for every strict buried match at once. For clarity, on one enclosing sphere define \(L(a)=\int(\dot u\,\partial_r u-u\,\partial_r\dot u)\,dS\), with the obstacles and the incident clock fixed during frequency differentiation. The equations for \(u,\dot u\) give \(L_K(a)-L_W(a)=2k\int_\Omega u^2\) by subtracting the variational Green identities. The common field outside \(W\) cancels those exterior volumes. This supplies a computable slope floor at every size without a compactness assumption on possible inner walls. A fixed-frequency measurement determines its lower bound for a proposed outer wall, while evaluating the physical frequency derivative itself takes additional data. If only existence of a common constant is wanted, the bound is uniform over \(d\) and any fixed compact band \(0<k_-\le k\le k_+\). For each \((d,k,a)\), \(|a|=1\), some point of the fixed supporting patch has nonzero conormal for that clock. Continuity of the exterior solution and boundary derivative for the fixed smooth \(W\), followed by a finite subcover of this parameter space, gives finitely many supporting points with a uniform lower bound for their largest reading. [Real Green-flux pairing](../../Schiffer_Ansh/scratchpad/nested-soft-double-flux.md)

## Testing sign-resolved pressure on the original exterior data

Consider a bounded native nonzero chamber \(C\) of a regular closed obstacle contained strictly in a reporting ball \(B\) with \(\lambda_1(B)>k^2\). The complex field \(U\) is obtained outside \(B\) by outgoing continuation. Choose a proposed exterior share \(O=C\setminus\overline B\), a union of measured nonzero components there. Choose an enclosing region \(Q\supset C\); the whole space is allowed. Fix a real clock \(u=\Re(aU)\) and let \(M_B\) be a measured upper bound on \(\int_{C\cap B}u^2\).

For completeness one can take \(f\) to be the measured trace of this clock masked to the chamber intervals on \(\partial B\), \(g\) its correspondingly masked outward derivative, and \(h\) the empty-ball solution with trace \(f\). Use a reporting radius with admissible traces, as in the masked lift. Write \(\beta=\int_{\partial B}fg\), \(Q_k(h)=\int_B(|\nabla h|^2-k^2h^2)\). For an admissible choice,
\[
 M_B=\left(\|h\|_{L^2(B)}+
       \sqrt{\frac{\beta-Q_k(h)}{\lambda_1(B)-k^2}}\right)^2 .
\]
A negative numerator excludes the assignment. Indeed the difference of the masked zero-extended physical clock and \(h\) is in \(H^1_0(B)\); its shifted energy is \(\beta-Q_k(h)\) by weak testing on the chamber. [Masked disk mass bound and trace hypotheses](317-plane-completion.md)

For each proposed supporting contact choose the kernel \(P_i\) from (1), extended by zero outside its half-space, and the clock reading \(r_i=q_i\). Interior data \(r_i=u(x_i)\) for \(x_i\in O\) can also be used, with \(P_i=G_{H_i}(t_i;x_i,\cdot)\) for any proposed half-space \(H_i\supset C\). They remain available near a critical supporting point where the derivative is zero. The Dirichlet heat kernel of a known enclosing polygon or other regular domain can replace the half-space kernel for interior tests. For each sign choose finitely many nonnegative weights \(b_{i,\pm}\). Set
\[
 T_\pm=\sum_i b_{i,\pm}P_i,\qquad
 D_\pm=\sum_i b_{i,\pm}e^{-k^2t_i}(\pm r_i)_+
                -\int_O T_\pm\,(\pm u)_+ .
\]
The necessary condition is entirely at the measured frequency:
\[
 \frac{(D_+)_{+}^{\,2}}{\int_{B\cap Q}T_+^2}
      +\frac{(D_-)_{+}^{\,2}}{\int_{B\cap Q}T_-^2}
                       \ \le\ M_B .                                    \tag{3}
\]
A zero denominator requires a nonpositive deficit and then contributes zero. Indeed the missing part of each nonnegative heat integral is supported in \(C\cap B\). Apply Cauchy--Schwarz there, then add using \(u_+u_-=0\). This retains the known pressure amplitude and sign throughout the exterior footprint and allows different observation times at different points.

In the planar \(kR\le2.367\) regime a rival requires a bounded native chamber in the certified polygon that reaches beyond \(3.10/k\) on both sides along one of 28 axes. Indeed absence of a bounded native chamber would identify the regular closed solid by disk coercivity. The chamber-front support proof places each such chamber in the polygon for rough walls; its three modes then give the same two-cap conclusion by the cut polygons. Use a reporting radius strictly between \(R\) and \(j_{0,1}/k\), and below \(3.10/k\). The extremal abscissas on that axis are then fixed by \(O\) alone. Both supporting half-planes and all exterior interior-point readings in (3) are measured once \(O\) is specified. A normal reading at an extremum additionally needs the inward sampling condition in (1); interior readings avoid that requirement. If every eligible exterior assignment on every possible axis violates (3) for some readings and weights, a different regular closed rival is excluded, regardless of its size or wall regularity. This is a data-dependent sufficient test. No computation here asserts that every measured pattern violates the inequality. [Chamber and opposite caps](310-opposite-caps.md) · [Variational rough recovery](312-rough-recovery.md)
