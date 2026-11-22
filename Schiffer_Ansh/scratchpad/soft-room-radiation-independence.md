# Independent radiation from touching recovered rooms

Fix one positive \(k\), one incident traveling plane wave in dimension \(n\ge2\), and an exact measured sound-soft far-field column. Use the recovered exterior \(R\), compact \(H=\mathbb R^n\setminus R\), its finitely many open interior rooms \(G_j\), and junction \(J=\bigcup_{i\ne j}\overline G_i\cap\overline G_j\). The connected \(R\) is regular open. The room theorem gives \(H=\bigcup_j\bar G_j\), \(J\) of zero \(H^1\) capacity, and an exterior corkscrew of positive relative radius at each boundary point for all sufficiently small scales. Write \(L=\Delta+k^2\), \(S=LU_R^0\) for the compact boundary distribution of the field extended by zero from \(R\), and \(S_j\) for its restriction to \(\partial G_j\setminus J\). Each is both a finite measure and an \(H^{-1}\) distribution. Put \(Q_j(\theta)=\langle S_j,e^{-ik\theta\cdot x}\rangle\). Up to a known common nonzero constant, \(\sum_jQ_j\) equals the measured column. A zero \(Q_j\) is equivalent to the availability of an empty local choice in that room. [Room theorem and exact occupation test](recovered-room-product-audit.md).

## 1. An algebraic direct sum of entire radiation ranges

For a compact \(K\), let \(X_K=\{s\in H^{-1}(\mathbb R^n):\operatorname{supp}s\subset K\}\), and let \(T_Ks(\theta)=\langle s,e^{-ik\theta\cdot x}\rangle\) on the unit sphere. Use a fixed spatial cutoff equal to one near all the rooms when testing such compact distributions. The operator maps into \(L^2\) for normalized angular measure and is compact, since testing against the cutoff exponentials gives uniformly bounded angular derivatives on bounded source sets.

**Direct-sum theorem.** For \(K_j=\bar G_j\), if \(s_j\in X_{K_j}\) and \(\sum_jT_{K_j}s_j=0\), then \(T_{K_j}s_j=0\) separately for every \(j\). Thus the full ranges are an algebraic direct sum even if some room closures have zero mutual distance. In particular all nonzero measured \(Q_j\) are linearly independent over the complex numbers.

Take the outgoing fundamental solution \(L\Phi=-\delta_0\). The field \(w=\Phi*\sum_j s_j\) belongs to \(H^1_{\rm loc}\), has zero far field, and vanishes on the connected \(R\) by Rellich's lemma and unique continuation. It is compactly supported. Cut it to an individual room as \(w_j=\mathbf1_{G_j} w\). Near a point of \(\partial G_j\setminus J\) there are no other closed rooms. Up to a null set, \(w_j=w\) there because \(w=0\) on \(R\). The null-set assertion follows from \(\partial R\subset\partial D\cup\{U_D=0\}\) for any one physical generator, using exterior analyticity. Away from \(J\), \(w_j\) hence lies locally in \(H^1\), with a.e. gradient \(\mathbf1_{G_j}\nabla w\), and \(Lw_j=-s_j\) locally. Its total \(L^2\) and first-derivative norms on the punctured set are finite. By \(H^1\) removability across a capacity-zero set, \(w_j\in H^1(\mathbb R^n)\). For example first truncate the real and imaginary components at bounded levels, apply the capacitary cutoffs and then increase the levels, with the truncation gradients bounded by the given \(L^2\) derivative. The \(H^{-1}\) distribution \(Lw_j+s_j\) supported on \(J\) vanishes by the same capacity property. Finally \(Lw_j=-s_j\) globally with \(w_j\) compactly supported; testing with every plane wave proves the conclusion.

Positive capacity at a common point set is an exact obstruction to this statement for the indicated source spaces. A compact intersection of positive \(H^1\) capacity carries a nonzero positive finite measure \(\mu\in H^{-1}\) (its Bessel equilibrium measure). For any fixed measured direction \(\theta_0\), the source \(e^{ik\theta_0\cdot x}\mu\) is supported in both rooms and has \(T s(\theta_0)=\mu(K)>0\). A point mass at a polar contact would likewise invalidate the assertion for source classes allowing such a mass, whereas in dimensions \(n\ge2\) it is outside \(H^{-1}\).

**What worked.** It is the *sum field* with zero radiation that can be cut without creating cross terms at a polar junction. Each individual source may have a nonzero exterior field. **Limit.** The direct sum is purely algebraic. Indeed, the range from every room containing an open ball is dense in \(L^2(\mathbb S^{n-1})\). A Herglotz density orthogonal to the patterns of all smooth compact sources in that ball produces an entire Herglotz wave vanishing in the ball, hence identically zero, and Fourier uniqueness makes the density zero. Therefore the angle between the full ranges of any two such rooms is zero, even for a fixed separated pair.

## 2. Exact spectral tests and extraction from the single total pattern

Let \(P=\sum_j Q_j\), the measured column with its fixed normalization removed. For \(I\) a subset of room indices write \(K_I=\bigcup_{i\in I}\bar G_i\). Then

\[
  P\in\operatorname{Ran}T_{K_I}
      \quad\Longleftrightarrow\quad Q_j=0\quad\text{for every }j\notin I.
\]

The reverse implication uses \(\sum_{i\in I}S_i\). For the forward one, subtract the putative source in \(K_I\) from \(\sum_iS_i\), apply the proof in experiment 1, and cut only to each omitted \(G_j\). Off \(J\) the putative source is absent from \(\bar G_j\), so \(LS_j\) is not needed: the cut field has source \(-S_j\) and compact support. The conclusion also holds for a linear combination \(\sum_j a_jQ_j\), with \(a_jQ_j=0\) necessary at every omitted index. This argument does not require that arbitrary \(H^{-1}\) distributions on a union of touching compact sets decompose into \(H^{-1}\) summands on each set.

For an eigenvalue test, let \(B_K=T_KT_K^*\) on the angular \(L^2\) space, taking the ordinary inhomogeneous \(H^{-1}\) norm on \(X_K\). For its positive eigenpairs \((\lambda_m,\psi_m)\), the above range condition is exactly

\[
   P\perp\ker B_K,\qquad
   \sum_{\lambda_m>0}\frac{|\langle P,\psi_m\rangle|^2}{\lambda_m}<\infty .
\]

This is the singular-value expansion of the minimum-norm preimage. In particular \(K=K_{\{j\}^c}\) tests compulsory occupation using just the measured total and all the other room supports. Each operator is specified by its set. Concretely the angular kernel of \(B_K\) is the \(H^1\) Gram kernel of the projections of cutoff plane waves onto the orthogonal complement of \(\overline{C_c^\infty(\mathbb R^n\setminus K)}^{H^1}\), with conjugations according to the chosen inner product. This follows from Riesz duality and the definition of distributional support. The projection is independent of the choice of cutoff equal to one near \(K\).

An alternative recovers the individual \(Q_j\) directly from \(P\). Form \(T:\bigoplus_j X_{K_j}\to L^2\) by summing the patterns, so \(TT^*=\sum_i B_{K_i}\). The known physical decomposition puts \(P\in\operatorname{Ran}T\), and

\[
   Q_j=\lim_{\alpha\downarrow0}B_{K_j}
                \left(\alpha I+\sum_iB_{K_i}\right)^{-1}P
      \quad\text{in }L^2 .
\]

Indeed \(T^*(\alpha I+TT^*)^{-1}P\) tends in the source direct sum to the minimum-norm solution by the spectral theorem. Its component patterns must be the original \(Q_j\) by independence. This reconstruction avoids applying \(L\) to the recovered exterior field. The room geometries must still be known.

A quantitative statement is possible for each specified source-norm budget \(M>0\), without positing such a budget on physical generators. If \(P\notin\operatorname{Ran}T_K\), then \(\operatorname{dist}(P,T_K\{s:\|s\|\le M\})>0\), since a compact operator sends a weakly compact ball to a compact set. When \(K\) contains a ball its far range is dense, and this distance is exactly

\[
 \left(\sum_m\left(\frac{\alpha}{\lambda_m+\alpha}\right)^2
                    |\langle P,\psi_m\rangle|^2\right)^{1/2},
 \qquad
 \sum_m\frac{\lambda_m|\langle P,\psi_m\rangle|^2}
                 {(\lambda_m+\alpha)^2}=M^2 .
\]

The unique \(\alpha>0\) follows by continuity, strict monotonicity, decay to zero at infinity and divergence at zero from Picard nonmembership. The formula is the constrained least-squares solution in the singular basis, or follows by introducing the multiplier \(\alpha\). It quantifies how much strength sources in the wrong rooms must spend to approximate the observed pattern.

**What worked.** Dropping one support gives an exact spectral certificate for compulsory occupation. Testing any norm tolerance against the unpenalized range cannot do this because its closure is already the whole angular space as soon as a room remains. **Limit.** The limits and Picard sums use exact data and give no uniform noisy-data reconstruction of the individual patterns.

## 3. Measured finite-dimensional angles

Let \(\mathcal C=\{j:Q_j\ne0\}\), with \(m=|\mathcal C|\). The Gram matrix of the nonzero patterns normalized in angular \(L^2\) is positive definite. Its least eigenvalue \(\lambda_*>0\) gives the exact largest constant in

\[
 \left\|\sum_{j\in\mathcal C}a_j Q_j\right\|_2^2
       \ge\lambda_*\sum_{j\in\mathcal C}|a_j|^2\,\|Q_j\|_2^2.
\]

In three dimensions the unnormalized Gram matrix has entries

\[
 G_{ij}=\iint \frac{\sin(k|x-y|)}{k|x-y|}
                      \,dS_i(x)\,d\overline{S_j}(y).
\]

A computable sufficient lower bound on the least normalized eigenvalue is \(1-\max_i\sum_{j\ne i} b_{ij}\), where

\[
 b_{ij}=\frac{\iint\min(1,1/(k|x-y|))\,d|S_i|(x)\,d|S_j|(y)}
              {\|Q_i\|_2\|Q_j\|_2}.
\]

Use one at the diagonal. For disjoint supports separated by \(s>0\), the numerator is at most \(\min(1,1/(ks))\|S_i\|_{\rm TV}\|S_j\|_{\rm TV}\). The full Gram test works whether this absolute-value estimate has a positive margin or not. The rank of the unnormalized Gram including the zero patterns is exactly the number of compulsory rooms.

These data-specific patterns are already independent on every nonempty open observation aperture by real analyticity. One can choose \(m\) directions there giving an invertible evaluation matrix by successively adding a row outside the span of the previous rows. Searching any preassigned dense sequence in the aperture finds those rows after finitely many evaluations when the nonzero patterns are given. This does not claim that a fixed finite list detects vanishing for all possible columns.

**What worked.** Exact Gram entries quantify angle for these specific measured functions; the infinite-dimensional full ranges behave differently. **Limit.** The quantitative margin is physical-configuration dependent, including when the true components are two smooth balls.

## 4. Sharp loss of the observed angle for two actual small balls

Fix two disjoint closed balls of positive radii and positive separation in scaled coordinates \(y\), and take as true obstacle their union scaled by \(\epsilon>0\). Keep \(k,d\) fixed, and write \(z=k\epsilon\). At all sufficiently small \(\epsilon\) the two actual balls are exactly the two recovered rooms, and both partial patterns are nonzero. Let \(q^0\) be the exterior normal derivative of the static conductor field \(h=1-p\), where \(p\) is the potential equal to one on both balls and zero at infinity. Define

\[
 b_j=\frac{\int_{\partial D_j}y\,q^0\,dS}{\int_{\partial D_j}q^0\,dS}.
\]

The Hopf lemma gives \(q^0>0\), so \(b_1,b_2\) lie in their respective disjoint balls and are distinct.

Here is the low-frequency justification. The static single-layer trace is an invertible operator from \(H^{-1/2}\) to \(H^{1/2}\) on a finite smooth union in three dimensions. The dynamic kernel is a small smooth-order perturbation at small \(z\), so its inverse and solution densities converge to the static ones, also in the fixed smooth boundary Hölder spaces. Equivalently exterior boundary estimates upgrade the local field convergence to \(C^1\) up to each sphere. Thus \(U(z)\to h\) locally up to the walls in \(C^1\). Positivity of the static real normal derivative and the exact zero trace give nonvanishing on the open part of a fixed exterior wall collar. On the rest of a fixed compact window, positivity of \(h\) gives a strict margin. For all \(|y|>M\), the \(L^1\)-bounded densities give a scattered field bounded by \(C/(M-M_0)\), uniformly for small \(z\), since the three-dimensional kernel has modulus \(1/(4\pi r)\). Choosing \(M\) large makes this smaller than the unit incident modulus. The entire open exterior is consequently nonzero, and equals \(A=R\). [Related low-frequency soft-wall argument](hard-mixed-data-carrier.md).

Let \(q_z=\partial_\nu U(z)\) be the scaled conormal on the original walls. Apart from the common spatial scaling factor the partial pattern is \(\int_{\partial D_j} e^{-iz\theta\cdot y}q_z(y)\,dS\). Write \(M_j(z)=\int q_z\), \(N_j(z)=\int yq_z\), so \(M_j(z)\to M_j(0)>0\), \(N_j(z)/M_j(z)\to b_j\). Taylor expansion uniform in \(\theta\) and division by the *angular mean* of the pattern yield

\[
 P_j(\theta)=1-iz\,\theta\cdot b_j+o(z)
\]

uniformly, since the linear angular term has zero mean and the undivided remainder is \(O(z^2)\). With normalized sphere measure, \(P_j-1\) is exactly orthogonal to the constants and \(\|\theta\cdot b\|_2=|b|/\sqrt3\). Unit normalization changes \(P_j\) by \(O(z^2)\). The imaginary part of the inner product of the two unit vectors is \(O(z^2)\), so choosing the optimal constant unit phase changes their distance only by \(O(z^2)\). It follows for their Hilbert-space angle and normalized minimum Gram eigenvalue that

\[
 \sin\angle(Q_1,Q_2)
     =\frac{k\epsilon}{\sqrt3}|b_1-b_2|+o(\epsilon),\qquad
 \lambda_*=\frac{k^2\epsilon^2}{6}|b_1-b_2|^2+o(\epsilon^2).
\]

The second equality also follows from half the squared distance of optimally phase-aligned unit vectors. This example uses actual one-wave soft scattering, not arbitrary equivalent sources.

**What worked.** Dividing by the angular mean removes the unknown first-order perturbation of the source charge. The remaining dipole moment separates the rooms at the leading order. **Limit.** There is no angle lower bound independent of the physical scale for these measured partial patterns. For every positive scale covered by the construction the angle is strictly positive.

## 5. Implications for connected generators

Every connected candidate solid lies in one room: its open connected interior is contained in \(\operatorname{int}H\). The scattering column is nonzero. Therefore if a connected generator exists, **exactly one partial pattern is nonzero** and every connected generator lies in that same compulsory room. It cannot send an open connecting tube through a zero-capacity junction while staying in \(\operatorname{int}H\). Conversely a unique nonzero \(Q_j\) permits all the other rooms to be simultaneously emptied by the room product. It ensures a generator supported entirely inside \(G_j\); that generator can still have multiple connected components.

Under the connected-generator hypothesis this gives an enlarged data-certified free exterior, the entire \(\mathbb R^n\setminus\bar G_j\), even when \(G_j\) is nonsmooth. The total \(I-\Phi*S_j\) there has the original far pattern and solves through all optional rooms. It equals the physical field of every connected candidate throughout that connected exterior by Rellich and continuation. Similarly, under the hypothesis of exactly \(m\) physical components, every optional room is empty: the \(m\) compulsory rooms already require one component each. The sum of the \(m\) compulsory outgoing potentials gives the physical total on the whole complement of their room closures. Indeed the complement of any selected union of closed rooms is connected. Each unselected room meets \(R\) across a small ball at an ordinary frontier point outside \(J\); existence of such points follows since \(J\) has zero \((n-1)\)-measure and the room contains a ball. Every remaining point of the open complement is in \(R\), in an unselected room, or approached by \(R\). This conclusion on physical emptiness uses the stated component-count hypothesis.

There is a verifiable converse with a regularity test. Suppose each compulsory \(G_j\) itself is a smooth admissible-shaped solid, more precisely with ordinary compact \(C^2\) one-sided boundary. The closures of these rooms are disjoint: two smooth solids with disjoint interiors meeting at a point must have opposed tangent half-spaces, forcing \(R\), and hence \(A\), into a thickness-\(O(r^2)\) slab in the small contact ball, contrary to its corkscrew. Each \(\mathbb R^n\setminus\bar G_j\) is connected as proved in the room audit. The union of the finitely many disjoint compulsory room closures has connected exterior by rerouting paths in disjoint outer collars.

This filled union is an actual physical generator. Take the outgoing convolution of the compulsory \(S_j\) with the sign appropriate to \(LU_R^0=S\), and add the incoming wave. On \(R\) it equals \(U_R\) by equality of their far fields and continuation in \(R\). Near \(\partial G_j\setminus J\) the connected exterior side of this smooth wall is in \(R\) (there is only one room in a neighborhood), giving zero trace there. The field is \(H^1_{\rm loc}\), and \(J\) has zero \((n-1)\)-dimensional measure and \(H^1\) capacity, so its Sobolev trace is zero on the whole smooth wall. The Helmholtz equation holds throughout the exterior of the chosen union by the convolution equation. This generator has exactly \(m=\operatorname{rank}G\) connected components. In particular if \(m=1\) and that one room has \(C^2\) wall, it is the **largest connected generator** and all connected rivals are contained in it. No regularity of the optional rooms is assumed.

In general the precise formal count from the product is the sum of the least numbers of physical components in the nonempty mandatory local options, minimizing separately at each compulsory room. Optional rooms can be emptied. The Gram rank is the immediate lower bound; smooth compulsory rooms as above make it sharp.

**What worked.** The room count is a measurement obstruction to connectedness, and a smooth compulsory room can supply a connected generator without any reconstruction of its unmeasured interior. **Limit.** One nonzero angular pattern alone cannot certify that a nonsmooth compulsory room has a connected local realization.
