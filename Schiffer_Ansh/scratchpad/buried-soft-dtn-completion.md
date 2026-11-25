# Exact saturation of the two-phase interior DtN comparison

Fix one traveling plane wave, a bounded connected smooth sound-soft outer obstacle \(G\subset\mathbb R^n\), \(n\ge2\), and a smooth compact trial solid \(\bar H\Subset G\). Suppose the two physical quadratures continue from the measured outer Cauchy traces into \(A=G\setminus\bar H\), with zero Dirichlet value at \(\partial G\), and finite \(H^1\) energy there. A buried rival \(K\subset H\) requires this continuation. Assume it has been fixed on any components involved. The normal on \(\partial H\) points into \(A\). Write \(f_i,g_i\) for the values and normal derivatives there, and put \(\lambda=k^2\). Assume that \(\lambda\) is off the Dirichlet spectrum of \(H\). The outer domain and the collar may be resonant.

## Experiment 1. An exact two-by-two condition for all nested linear trial spaces

Let \(p_i\) solve the regular Helmholtz Dirichlet problem in \(H\) with data \(f_i\). Use \(Q_J(v,w)=\int_J(\nabla v\cdot\nabla w-\lambda vw)\). The measured symmetric matrix is

\[
 M_{ij}=\langle f_i,\Lambda_H(\lambda)f_j-g_j\rangle_{\partial H}.
\]

The symmetry of the measured term follows from Green's identity on \(A\) and zero outer trace. Define \(z_i\in H^1_0(G)\) by gluing the measured \(u_i\) on \(A\) to \(p_i\) on \(H\). Then \(Q_G(z_i,z_j)=M_{ij}\), and \(Q_G(z_i,t)=0\) for every \(t\in H^1_0(H)\).

The following finite test is **necessary and sufficient** for a closed linear subspace \(V\) with

\[
 H^1_0(A)\subset V\subset H^1_0(G)
\]

to carry two weak threshold eigenfunctions that agree with the measured fields on all of \(A\) and have the measured outer conormals:

\[
 n_+(M)\ \le\ N^<_H(\lambda).
\]

Indeed their corrections \(t_i\) to \(z_i\) belong to \(H^1_0(H)\) with zero extensions and satisfy \(Q_H(t_i,t_j)=-M_{ij}\). The index bound follows by the spectral theorem. Conversely diagonalize \(M\) by an orthogonal change of the two real phases. Realize each positive eigenvalue of \(M\) as the opposite of a negative energy using a distinct lower Dirichlet mode on \(H\); realize each negative eigenvalue using a distinct higher mode; take zero for a zero eigenvalue. Scale the modes to achieve precisely the required magnitudes, then undo the basis change. Write \(v_i=z_i+t_i\) and set

\[
 V=\{v\in H^1_0(G):Q_G(v_1,v)=Q_G(v_2,v)=0\}.
\]

This is a closed subspace of codimension at most two, contains the two \(v_i\) by construction and contains all \(H^1_0(A)\) by the interior equation on \(A\). The two physical phases are independent on \(A\) by their exterior continuation. They are exact threshold modes of the restricted form on \(V\); if an ambient Hilbert space is desired take its closure in \(L^2(G)\). Their outer conormals are physical as they equal the input fields on the whole collar. This also preserves the outer weak response against arbitrary inhomogeneous boundary controls, using lifts confined to the collar and tests in \(V\).

Every actual \(H^1_0(G\setminus K)\) is such a subspace. The constructed space generally lacks locality: multiplying its elements by smooth interior cutoff functions need not preserve it. The theorem proves saturation for *all arguments using only nested closed linear form domains and these two continued solutions*. Domains defined by local walls supply strictly more hypotheses.

## Experiment 2. Relation to finite probes and a physical high-index witness

The previous [finite eroded-support index test](eroded-room-schur-capacity.md) also tests \(m\) piecewise Helmholtz comparisons against both physical phases. For nonresonant endpoints write \(J=N_G^<(\lambda)-N_A^<(\lambda)\) and \(L=N_H^<(\lambda)\). The comparison form has at most \(J-L\) negative directions: all its vectors are form-orthogonal to \(H^1_0(H)\) and \(H^1_0(A)\). Bordering it with exactly two physical rows adds at most two negative directions by inertia interlacing, regardless of the number of probes, their amplitudes, and the measured entries. Consequently \(L\ge2\) makes the finite upper-index inequality automatic. The preceding construction shows this limitation survives every simultaneous finite collection of boundary controls applied to the same pair of physical solutions in this linear relaxation.

For an exact physical example take \(G=B_a\) and \(H=B_b\) concentric in any dimension. Choose \(\lambda>\lambda_2(B_b)\) away from the ball's Dirichlet eigenvalues, with arbitrary \(a>b\). The measured soft sphere's field continues smoothly on every positive-radius annulus as follows directly from the regular/Bessel and outgoing/Hankel spherical expansion of the incident plane, with factorially decaying outer scattering coefficients. It supplies both required collar fields. The test always passes, including at arbitrarily large \(ka\). Every smaller *concentric soft sphere* nevertheless has a different column. In large angular degree \(l\), its real Dirichlet radial mode in the annulus cannot have both radii as zeros: the angular potential \(l(l+n-2)/r^2\) exceeds \(k^2\) throughout, forcing such a two-endpoint solution to vanish by integration by parts. Its coefficient for the incident plane is nonzero and its total radial function is nonzero by the Bessel Wronskian. In fact the [full sphere theorem](soft-disk-angular-fibers.md) identifies the outer sphere against arbitrary admissible soft rivals. Thus the saturated situation occurs on genuine one-column data of uniquely identifiable shapes.

## Experiment 3. Optimal quantitative cost despite saturation

Let \(\mu_1\ge\mu_2\ge\cdots>0\) be just the positive eigenvalues of \(M\), and order the lower Dirichlet eigenvalues \(\lambda_j(H)<\lambda\) increasingly. Every actual buried rival pays

\[
 \sum_{i=1}^2\|u_i^{\,0}-p_i\|_{L^2(H)}^2
 \ \ge\ \sum_{j:\mu_j>0}\frac{\mu_j}{\lambda-\lambda_j(H)}.
\]

Here the candidate quadratures \(u_i^{\,0}\) are zero-extended through the unknown solid. To see the rank-sensitive denominator, rotate to the positive eigenspace of \(M\), of dimension \(r\). Write \(C\) for the matrix of the corresponding corrections' coefficients in the strict lower eigenspace, and \(\Delta=\operatorname{diag}(\lambda-\lambda_j(H))\) decreasing. Then \(C^t\Delta C\succeq\operatorname{diag}(\mu_1,\ldots,\mu_r)\), because the higher-mode contributions are nonnegative. The squared singular values \(s_j^2\) of \(\Delta^{1/2}C\) satisfy \(s_j^2\ge\mu_j\). The spectral rearrangement inequality gives \(\|C\|_{\mathrm{HS}}^2\ge\sum_{j=1}^r s_j^2/(\lambda-\lambda_j(H))\): expand \(\Delta^{-1}\) in its eigenbasis and align the largest weights \(s_j^2\) with its smallest eigenvalues. Full correction norms are at least this partial trace.

This bound is the infimum in the closed-linear-space relaxation. Use the first \(r\) eigenfunctions exactly for the positive \(\mu_j\); realize any positive-energy corrections required by the negative eigenvalues of \(M\) at arbitrarily high spectral indices, with vanishing mass. In particular a known upper bound for the interior correction mass, or an upper bound on physical mass plus the computed regular-lift norms by the triangle inequality, can still give exclusion in a core above its second eigenvalue. Without such independent control, the data yield an optimal lower cost and the completion attains it in the limit.

**What worked.** The single trace matrix characterizes existence in the linear relaxation and gives an exactly sharp weighted lower mass. Actual sphere data at any large size show the obstruction to proving uniqueness with this comparison alone.

**What failed.** Arbitrary probe counts or outer boundary variations preserving domain inclusion do not recover the locality of a buried soft obstacle. A nucleus with two strictly lower modes completes every two-row energy matrix when the shell continuation exists. No geometry-independent upper mass for physical rivals follows from those hypotheses.

## Experiment 4. Star centers supply the missing upper mass at high index

For any actual strictly buried \(C^2\) rival \(K\subset H\), the two phases vanish on both walls of \(G\setminus K\). For each real phase combination \(v\) the Rellich multiplier \((x-c)\cdot\nabla v\) gives

\[
 2k^2\int_{G\setminus K} v^2 =
 \int_{\partial G}(x-c)\cdot\nu_G\,|\partial_{\nu_G}v|^2
 -\int_{\partial K}(x-c)\cdot\nu_K\,|\partial_{\nu_K}v|^2 .
\]

Indeed the divergence of \(2((x-c)\cdot\nabla v)\nabla v-(x-c)(|\nabla v|^2-k^2v^2)\) equals \((2-n)|\nabla v|^2+n k^2v^2\), whose integral is \(2k^2\int v^2\) by the zero-boundary equation. A star center \(c\) of \(K\) makes the second wall term nonnegative. Define \(D(c)_{ij}=\int_{\partial G}(x-c)\cdot\nu_G\,q_iq_j\) with measured outer conormals \(q_i\). A necessary finite matrix test for a star-shaped rival is existence of \(c\in\bar H\) with

\[
 D(c)\succeq 2k^2 \left(\int_A u_i u_j\right)_{ij}.
\]

If a convex feasibility search is preferred, relaxing \(c\) to \(\operatorname{conv}\bar H\) preserves the exclusion direction. The right side can be strengthened in every individual real direction \(\beta\): add \(2k^2(\sqrt{(\beta^tM\beta)_+/(k^2-\lambda_1(H))}-\|p_\beta\|_{L^2(H)})_+^2\) to its quadratic form when \(k^2>\lambda_1(H)\), by Experiment 3 and the reverse triangle inequality. Independently, if the plain bound fails for a given \(c\), the difference gives a measured lower bound on the weighted *negative* part of the inner-wall integral in that direction, necessary for any non-star-shaped rival as well.

The high-index exclusion is physically attained with a single round trial. Fix \(k>0\), and fix any prescribed count \(N\). Select \(L\) with \(N^<_{B_L}(k^2)\ge N\) and \(k^2\) off the spectrum, and a true ball \(G=B_a(0)\) with \(a>2L\). The continued sphere field on annuli has unbounded \(L^2\) mass as their inner radius tends to zero. Indeed in any sufficiently high fixed angular degree \(l\) the incident plane has a nonzero spherical harmonic coefficient, and its scattered outgoing radial coefficient is a nonzero known multiple of \(J_{l+(n-2)/2}(ka)/H^{(1)}_{l+(n-2)/2}(ka)\): the numerator is nonzero for sufficiently large \(l\). Its small-\(r\) leading radial term is \(c r^{2-n-l}\), which is not square integrable for \(l\ge2\). One such degree and angular orthogonality suffice.

Choose any unit \(e\perp d\) and write \(H_\epsilon^\pm=B_L(\pm(L-\epsilon)e)\). Reflection reversing \(e\) fixes the physical sphere and incident wave, so the measured mass in the two complements is identical. At every point of \(|x|>\sqrt{2L\epsilon}\), the two balls cannot both contain \(x\): adding the two squared distance inequalities would give \(|x|^2+(L-\epsilon)^2\le L^2\). Thus each complement retains at least half the mass of the concentric annulus \(\sqrt{2L\epsilon}<|x|<a/2\). This tends to infinity, while \(\sup_{c\in\bar G}\operatorname{tr}D(c)\) is finite. For small \(\epsilon\) the test excludes every buried star-shaped rival in either round core despite its arbitrarily many lower modes. Each measured integral admits a finite compact truncation inside the known collar if a strict numerical witness is desired.

**What worked.** The actual Dirichlet wall sign supplies an upper mass uniform over the proposed star-shaped rivals. It can reject every such rival even when all two-phase linear index tests pass. **Limit.** The weighted pressure on a reentrant inner wall may have either sign, so the same calculation yields a required amount of negative pressure rather than exclusion for unrestricted shapes.
