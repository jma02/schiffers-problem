# A last pair must preserve the same cavity mode at two localized openings

Suppose the two candidate obstacles leave a bounded common fluid region. When either candidate is considered separately, some of the other one's material becomes fluid and enlarges this region through an opening. For a one-wave match, each enlarged region must have two independent Dirichlet modes at exactly the measurement energy. They are the real and imaginary parts of that candidate's total pressure. A localized opening can cause a large shift along one direction in the space of nearby cavity modes. **One of the two necessary modes must survive the much smaller shift in the remaining directions.** The following finite-geometry test works for a cluster of any multiplicity. If the original cavity has one simple mode within that smaller tolerance, both openings must nearly miss that same mode.

## A frequency interval controlled by the second response

Let \(Q\) be bounded and connected in \(\mathbb R^n\), \(n\ge2\), and let \(P\subset Q\) be a nonempty open set with an open ball in \(Q\setminus P\). There is no regularity assumption. On the \(L^2\) space of a containing ball put \(T_V=(-\Delta_V^D+\kappa^2)^{-1}\), extended by zero, for a fixed \(\kappa>0\). Choose a finite real span \(X\) of \(m\ge2\) orthonormal core eigenfunctions on \(P\), with orthogonal projections \(\Pi\) onto \(X\) and \(S=I-\Pi\). Write
\[
 r=(k^2+\kappa^2)^{-1},\quad C=T_P|_X,\quad
 A=\Pi(T_Q-T_P)\Pi|_X,\quad a_1\ge a_2\ge\cdots\ge0
\]
for the measured inverse energy, the core operator, its compressed change, and the eigenvalues of that change. Set
\[
 g=\operatorname{dist}(r,\sigma(T_P|_{X^\perp})),\qquad
 \delta=\|T_Q-T_P\|,\qquad q=\delta/g .
\]
Assume \(\delta<g\). If \(k^2\) has multiplicity at least two on \(Q\), **some core slot \(\theta\) of \(C\) satisfies**
\[
             r-e\ \le\ \theta\ <\ r,\qquad e=a_2/(1-q) .       \tag{1}
\]
In ordinary Dirichlet energy this is a slot strictly above \(k^2\), at most \((r-e)^{-1}-\kappa^2\) when \(e<r\). The first change \(a_1\) can be much larger than \(e\). In particular a rank-one response cannot account for a match under these hypotheses. A multiplicity of at least \(p\le m\) gives (1) with \(a_p\). There is also a version for any core, without a spectral gap or a chosen cluster. Write \(s_p\) for the \(p\)-th largest eigenvalue of the full positive compact difference \(T_Q-T_P\). If \(T_Q\) has \(b\) slots strictly above \(r\) and at least \(p\) at \(r\), then \(r-s_p\le\lambda_{b+1}(T_P)<r\), numbering inverse energies decreasingly. This follows directly from the eigenvalue inequality for \(T_Q=T_P+(T_Q-T_P)\) and strict domain monotonicity. The cluster version allows a much smaller opening response even when the full resolvent difference is large on unrelated modes. [Previous pocket window](335-pocket-window.md)

Put \(D=T_Q-T_P\succeq0\). Eliminating the \(X^\perp\) coordinates at \(r\) gives a symmetric matrix \(F=C+B\), where
\[
 B=A+\Pi DS(r-ST_QS)^{-1}SD\Pi|_X,\qquad
                 A/(1+q)\preceq B\preceq A/(1-q) .
\]
Here the inverse acts on \(X^\perp\). To prove both inequalities throughout \(\delta<g\), set \(L=D^{1/2}|_X\) and \(J=D^{1/2}S(r-T_P|_{X^\perp})^{-1}SD^{1/2}\). The Neumann expansion in the complementary block gives \(B=L^*(I-J)^{-1}L\), term by term; equivalently apply the resolvent identity. Since \(J=J^*\), \(\|J\|\le q<1\), and \(L^*L=A\), the bounds follow. Projection identifies the full \(r\)-eigenspace of \(T_Q\) with \(\ker(F-r)\). The number of eigenvalues of \(T_Q\) above \(r\) equals the count for \(F\) plus that for \(ST_QS|_{X^\perp}\), by completing the square for \(T_Q-r\). The latter count agrees with that for \(T_P|_{X^\perp}\) along the straight perturbation path since \(\delta<g\). [Complementary block identity](336-geometry.md)

Order the eigenvalues on \(X\) decreasingly and put \(b=\#\{\lambda(F)>r\}\). If the multiplicity is at least \(p\), then \(\lambda_{b+1}(F)=\lambda_{b+p}(F)=r\). The inequality for eigenvalues of a sum obtained by discarding the first \(p-1\) eigendirections of \(B\) gives
\[
 r=\lambda_{b+p}(C+B)\le\lambda_{b+1}(C)+\lambda_p(B)
                         \le\lambda_{b+1}(C)+a_p/(1-q) .
\]
Also \(\lambda_{b+1}(C)\le r\). If equality held, \(C\) could have at most \(b\) slots strictly above \(r\), because \(C\preceq F\). Adding the common complementary count \(s\) would put the full operators \(T_P\) and \(T_Q\) both at \(r\) in position \(s+b+1\): \(T_P\) has at least \(s+b+1\) slots at or above \(r\), and \(T_P\preceq T_Q\). In fact every positive ordered resolvent eigenvalue strictly increases from \(P\) to \(Q\). Otherwise a combination of core modes extended by zero would be an eigenfunction of the connected \(Q\) vanishing on the omitted ball, by the min–max principle. This proves strictness and (1).

## Identifying the nearly unaffected mode

Suppose there is exactly one core slot in the window of (1), it is simple, and \(\phi\) is its unit eigenvector. Put \(\gamma=\min|\theta'-r|>0\) over the other slots of \(C\), including multiplicities. Choose a unit \(v\) in the projection of the two-dimensional space spanned by the original pressure quadratures on \(Q\), perpendicular to one top eigenvector of \(B\). This is possible by injectivity of projection, even when there are other threshold modes. Then
\[
 \|(C-r)v\|=\|Bv\|\le e,\quad
 (v,Av)\le (1+q)e,\quad
 \min_\pm\|v\mp\phi\|\le\sqrt2\,e/\gamma.                         \tag{2}
\]
The last inequality follows by projecting \(v\) onto the other core modes. No simplicity is needed for the top eigenvalue of \(B\). The corresponding real combination \(u\) of the two actual pressure quadratures, scaled so \(\Pi u=v\), satisfies \(Su=(r-ST_QS)^{-1}SDv\). Consequently
\[
 \min_\pm\|u\mp\phi\|_{L^2}
       \le \sqrt2\,e/\gamma+\frac{\sqrt{\delta(1+q)e}}{g-\delta}.       \tag{2a}
\]
This controls one physically excited phase on the whole enlarged room, including the fluid beyond the core. All functions are extended by zero. The inverse bound and \(D^2\preceq\delta D\) give the second term.

To compute an opening's action, suppose \(P\) now has smooth wall, and choose real orthonormal modes \(f_l\) of energies \(\lambda_l\) spanning \(X\). On the wall set
\[
 h(x)=\left(\frac{\partial_\nu f_l(x)}{\lambda_l+\kappa^2}\right)_{l=1}^m .
\]
The mouth is \(\Gamma=\partial P\cap Q\). On \(H^1_0(Q)\) with the screened energy norm, let \(w\) be the squared dual norm of trace integration over \(\partial P\). Traces of these functions vanish almost everywhere off \(\Gamma\), by compactly supported approximation in \(Q\). For nonempty \(\Gamma\), \(w>0\). Fix a boundary point \(p_0\) and put \(\tau=\sup_{x\in\Gamma}|h(x)-h(p_0)|\). Green's identity gives the exact equality
\[
      z^TAz=\left\|v_0\longmapsto
                      \int_{\partial P}(z\cdot h)\,v_0\,dS
                   \right\|_{(H^1_0(Q),\|\cdot\|_\kappa)'}^2 .
\]
Indeed the Riesz vector of this functional agrees up to sign with \((T_Q-T_P)\sum_l z_l f_l\), by the variational equation and zero extension. Its squared energy is \(z^TAz\) by orthogonal projection onto the smaller Dirichlet space. Replacing \(h\) by its value at \(p_0\) costs at most \(\tau\sqrt w\) in operator norm, using \(|v_0|\) as a test for the positive trace integral. The constant-vector approximation has rank at most one. Therefore
\[
 a_2\le w\tau^2,\qquad
 |h(p_0)\cdot\phi|\ \le\
     \tau+\sqrt{\frac{(1+q)e}{w}}
              +\sqrt2\,|h(p_0)|\,\frac e\gamma .                      \tag{3}
\]
Coefficients of \(\phi\) here use the displayed orthonormal basis. The same triangle inequality applied to \(v\) in (2) proves (3). This estimate also covers a vanishing conormal vector at the mouth center.

For two crossing candidates take the same core \(P\) and \(X\) on both sides and compute \(e_1,e_2\). If there is just one simple core slot in \([r-\max(e_1,e_2),r)\) and the other slots have positive distance from \(r\), (1) selects the same \(\phi\) twice. Apply (3) separately at the two openings. In any sequence of smooth cores converging in \(C^3\) to a fixed smooth cavity, a fixed finite eigencluster has uniformly Lipschitz conormal vectors after pullback. If both attached rooms converge in Dirichlet space to the same cavity, the complementary gap stays positive when \(X\) contains the full limiting cluster, while \(\delta_i\to0\). Mouths concentrated within distance \(\epsilon_i\) of their centers have \(\tau_i=O(\epsilon_i)\). It follows that if
\[
           \max_i w_i\epsilon_i^2=o(\gamma),
\]
and the simple core slot is uniquely selected as above, **the same limiting core eigenfunction has zero normal derivative at both mouth centers**. One can take a subsequence of normalized modes and centers. No relation between the opening strengths is required. The conclusion permits arbitrarily large multiplicity of the limiting cavity eigenvalue, provided its moving core resolves the selected slot at the stated scale. For an unresolved doublet the [two-mode comparison](336-geometry.md) instead constrains both conormal vectors together.

## What happens to the two actual fields in one trapped pocket

There is also a test requiring neither localized openings nor a smooth core. Suppose a sequence of pairs matches with \(k_j\to k_0>0\), and both candidates approach a compact screen with just one cavity \(P_0\) in Dirichlet-space convergence in a fixed guard ball. Write \(P_j\) for the dominant connected trapped common-fluid pocket and \(Q_{ij}\supset P_j\) for the discrepancy of each owner containing it. The [one-cavity theorem](335-screen-list.md) gives convergence of all three Dirichlet spaces to that of \(P_0\); each \(Q_{ij}\setminus P_j\) contains a material ball. Let \(m\) be the multiplicity of \(k_0^2\) on \(P_0\). On \(P_j\), write \(V_{ij}\) for the real span of the real and imaginary parts of the actual \(i\)-th total field. It is two-dimensional by continuation in that candidate's connected exterior. For all large \(j\),
\[
               2+\dim_{\mathbb R}(V_{1j}\cap V_{2j})\ \le\ m .            \tag{4}
\]
In particular, at a limiting double eigenvalue the two actual fields have **no common nonzero real quadrature on any open subset of the pocket**, even allowing different phases and amplitudes on the two sides. At a double or triple eigenvalue they cannot be two determinations of the same complex field on the pocket. This includes arbitrary variational regular-closed walls.

Indeed, a shared real solution \(f\) on the pocket has zero Dirichlet data there. For rough walls take the two zero-extended physical phases \(f_1,f_2\) equal to \(f\) on \(P_j\). After a common nonnegative spatial cutoff identically one on the bounded rooms, \(\min(f_1^+,f_2^+)-\min(f_1^-,f_2^-)\) is in \(H^1_0\) of the common fluid on the guard ball: it vanishes quasi-everywhere on both solids. Restriction to the component \(P_j\) and zero extension puts \(f\) in \(H^1_0(P_j)\). Unique continuation on that connected pocket extends an equality of germs to all of it. Thus the common real subspace accounts for its dimension in eigenvalues of \(P_j\) exactly at \(k_j^2\). Independently, \(Q_{1j}\) has at least two slots at \(k_j^2\). At the same ordered indices \(P_j\) has two slots strictly above \(k_j^2\) by domain monotonicity. Spectral convergence puts both of these slots in the isolated cluster at \(k_0^2\); the indices are bounded by comparison with the guard ball. The cluster has exactly \(m\) slots. This proves (4).

For \(m=2\) the lack of exact common real phases holds even though the two spaces of *normalized discrepancy modes*, extended by zero to the guard, both tend to the same limiting two-plane in \(L^2\). This follows from compact convergence of the isolated spectral projections on the rooms, each eventually of rank two and spanned by the native pressure phases. Consequently an argument using only their limiting equality loses the distinction needed at finite \(j\).

Equation (4) excludes a match for \(m\le3\) whenever the two candidate totals have single-valued Helmholtz extensions on open sets containing their respective physical exteriors and the intersection of these sets has a path from the unbounded common exterior into the pocket. Equality follows along that path by unique continuation and supplies two common phases, which would require \(m\ge4\). For \(m=2\) it already suffices that one nonzero real phase common on the unbounded exterior admits this continuation. Each extension must agree with its owner's actual field where it reenters the pocket. Establishing that condition just from the exterior germ remains the difficulty.

## A three-dimensional example

Let the moving common core be the unit ball stretched by factors \(1+s c_x,1+s c_y,1+s c_z\) on three orthogonal axes, where \(s\downarrow0\) and the three constants differ. Near the first angular-order-one Dirichlet eigenvalue of the ball, the core has three simple modes, odd respectively in \(x,y,z\) and even in the other coordinates. At \(s=0\) their normal derivatives on the sphere are common nonzero constants times \(x,y,z\). Each parity branch is simple. Its first eigenvalue derivative is given by \(-c_*\int_{S^2}x_i^2\sum_l c_l x_l^2\,dS\), \(c_*>0\), by the Dirichlet shape derivative. The sphere moments satisfy \(\int x_i^4=3\int x_i^2x_l^2\) for \(i\ne l\), so the three branches have different slopes. The corresponding inverse energies are separated by at least \(c s\). The ball level in question lies strictly between the first radial level and both the next radial and angular-order-two levels, by Bessel interlacing and monotonicity in angular order. [Bessel zeros](https://dlmf.nist.gov/10.21.i)

Suppose one owner's mouths concentrate near the direction \((1,1,0)/\sqrt2\) and the other's near \((0,1,1)/\sqrt2\), with both discrepancy domains converging in Dirichlet space to the ball. If \(\max_i w_i\epsilon_i^2=o(s)\), no matching sequence can approach this triple resonance. Indeed (1) places the measured inverse energy within \(o(s)\) above one core slot, and the other two have distance at least \(c's\). The first mouth requires the \(z\) mode, the second the \(x\) mode. Each mouth individually has a dipole with zero conormal there. They select different modes. For example the rate assumption follows from \(\epsilon_i\le\epsilon\) and \(s=\epsilon^3\): the trace theorem on the uniformly smooth cores gives \(w_i\le C|\Gamma_i|\le C'\epsilon^2\) regardless of the shape beyond the mouth.

To see why the *common* measured energy matters algebraically, take the core resolvent matrix \(C=cI+h\,\operatorname{diag}(1,0,3)\), with \(0<c<1\) fixed and \(h>0\) small. Put \(u=(1,1,0)/\sqrt2\), \(v=(0,\sqrt{11/18},\sqrt{7/18})\). Add either \(h^2 I+(12h/5)uu^t\) or \(h^2 I+(12h/5)vv^t\). The first gives a double level \(c+3h+h^2\); the second gives a double level \(c+h+h^2\). In the two-dimensional moving blocks the rank-one eigenvalue equation is \(1=(12/5)\sum_i |u_i|^2/(3-C_i)\) or \(1=(12/5)\sum_i |v_i|^2/(1-C_i)\), respectively, where \(C_i=1,0,3\) and the sum omits the fixed coordinate. Each sum equals \(5/12\). Thus equal strengths can produce exact doublets for both extensions at distinct levels. These matrices illustrate the test; they do not produce two scattering obstacles.

This comparison excludes proposed crossing pairs at the original prescribed wave. A general matching pair need not have a common cavity with localized openings, and a resolved cavity mode may have zero conormal at both sites. The separate nested alternative remains. Sharp one-opening eigenvalue asymptotics for shrinking tubes are due to Abatangelo and Ognibene. Here the two attachments need only satisfy the stated form bounds and are tested at one common frequency. [Abatangelo–Ognibene](https://arxiv.org/abs/2301.11729)
