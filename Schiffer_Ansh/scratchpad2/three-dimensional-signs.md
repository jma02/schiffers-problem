# A pressure sign test at the first dipole of a rough three-dimensional ball

Let \(B\) be the unit ball in \(\mathbb R^3\). Its first excited Dirichlet level is \(\mu=\kappa^2=\lambda_2(B)=\lambda_3(B)=\lambda_4(B)\), where \(\kappa=4.493409\ldots\) is the first positive root of \(j_1\). Consider smooth connected hosts with connected boundary and exterior satisfying
\[
                     B_{1-\epsilon}\subset W\subset B_{1+\epsilon}.
\]
Use the full complex far field of a unit-amplitude traveling plane at one \(k,d\).

**Exclusion.** There are \(\epsilon,\eta>0\) such that every such host and every incident direction are distinguished from every distinct smooth star-shaped sound-soft obstacle for \(|k^2-\mu|<\eta\). The star center is allowed to vary. Competitors can approach the outer wall arbitrarily closely. Neither the squeeze nor the competitor class requires a curvature bound or a lower inradius. In particular the interval includes frequencies above the first dipole level of the reference ball. By reducing the squeeze one may also ensure that the common interval extends above the individual hosts' third eigenvalues, by ordinary domain monotonicity.

More generally, fix \(M<\infty\). For a sufficiently small squeeze and a sufficiently small interval about \(\mu\), every strictly buried matching rival \(K\Subset W\) would have to satisfy
\[
        \min_{|\alpha|=1}\|\Re(\alpha U_K)\|_{L^2(W\setminus K)}>M .   \tag{1}
\]
Here \(U_K\) is the *physical* total for the illuminating plane. The phases may be selected after seeing the obstacle. Thus the smaller eigenvalue of their two-by-two real shell mass matrix tends to infinity on any sequence of strict matches approaching this sphere and frequency. For (1) one can replace the inner-ball inclusion by exterior Dirichlet Mosco convergence of \(W_j\) to the ball, retaining \(W_j\subset B_{1+o(1)}\). In dimension three merely approximating a solid by a connected dense thin set need not give this Mosco convergence.

## Two dipoles remove the unknown material from the interior limit

Suppose \(k_j^2\to\mu,\ \epsilon_j\to0,\ d_j\to d\) with strict matches \(K_j\Subset W_j\). Write \(C_j=W_j\setminus K_j\). In this connected shell the two independent real physical phases are Dirichlet eigenfunctions at \(k_j^2\). Independence follows by analytic continuation to the traveling plane at infinity, and shell connectivity follows by rerouting exterior paths along the free connected collar of \(\partial W_j\). The ground state has strictly lower eigenvalue. The shell therefore has a three-dimensional trial space with energy at most \(k_j^2\) times its mass. Extend these trials by zero to a fixed reporting ball.

Impose \(L^2\)-orthogonality to the first filled-unit-ball eigenfunction extended by zero; at least two dimensions remain. Take an orthonormal pair of trials in that kernel. By compactness, along a subsequence they have orthonormal \(L^2\) limits in \(H^1_0(B)\): their supports stay in \(B_{1+o(1)}\), and weak \(H^1\) convergence supplies the zero trace. Both limits are orthogonal to the filled ground state. Each has limiting superior energy at most \(\mu\), so both must belong to the ball's dipole space, and energy saturation gives strong \(H^1\) convergence. The two limiting dipoles vanish simultaneously in the interior only along one diameter \(\ell\), since their angular parts are independent linear forms and their radial factor is positive.

Every compact subset of \(B\setminus\ell\) has locally vanishing relative \(H^1\) capacity of the omitted material \(C_j^c\). Indeed on a small ball where one limiting dipole has modulus at least \(c>0\), take a fixed cutoff times \(\min(1,|\phi-v_j|/c)\) using its strongly converging trial \(v_j\). This equals one quasi-everywhere on the excluded set in a smaller ball, where \(v_j=0\). The cutoff's \(H^1\) norm tends to zero by strong convergence. Use a finite cover for a compact set.

If unit phases \(a_j=\Re(\alpha_j U_{K_j})|_{C_j}\) had bounded \(L^2\) norms, their exact eigenfunction energies would also be bounded. Take \(\alpha_j\to\alpha\), and extend by zero to get a weak \(H^1\), strong \(L^2\) limit \(a\in H^1_0(B)\). The preceding capacity cutoffs give strongly converging admissible tests for every smooth test supported off \(\ell\). Thus \(a\) solves the free Helmholtz equation there. The line segment is locally of zero \(H^1\) capacity in three dimensions (use logarithmic cutoffs in its two transverse coordinates), so the equation holds in all of \(B\). The limit is zero or a genuine dipole at \(\mu\).

## Positive and negative parts retain the measured sign

Write \(q_j=\partial_{\nu_{W_j}}\Re(\alpha_j U_{W_j})\), taking the normal toward the exterior. Exterior Mosco convergence, automatic for the two-sided ball squeeze, gives strong \(L^2\) convergence of zero-extended host totals on a reporting ball. Their weak Helmholtz equations therefore give distributional convergence of \(q_j\,dS\) to \(q\,dS\), the corresponding physical conormal of the unit ball. They have uniformly bounded variation by testing the Kato measures of the host totals. [Pressure-measure proof](folded-wall-audit.md)

In the zero-extended *shell* field, the positive measure \((\Delta+k_j^2)(a_j)_+\) contains \((q_j)_-\,dS\) on \(\partial W_j\), where \(f_-=\max(-f,0)\). Indeed from an outer wall with positive inward shell values the outward derivative is negative. The same equation for \((a_j)_-\) contains \((q_j)_+\,dS\). The measured conormal equals the shell's outward derivative there by continuation across the native outer wall. The remaining nodal and inner-wall masses are nonnegative. Strong \(L^2\) convergence passes the two Kato measures to the corresponding measures of \(a\). Weak lower semicontinuity of the positive and negative parts of the signed exterior pressures, followed by restriction of the resulting measure inequalities to the smooth limiting sphere, gives
\[
             (q)_+\le(\partial_\nu a)_+,\qquad
             (q)_-\le(\partial_\nu a)_- \quad\text{on }\partial B.      \tag{2}
\]
The inequalities hold pointwise by continuity. The boundary masses of the positive and negative parts of a smooth zero-trace solution are obtained by the one-sided normal derivative, including at zero conormals by continuity of the gradient.

The real conormal \(q\) cannot vanish on an open patch. Zero Dirichlet and Neumann data would continue the real phase as zero throughout the exterior, contradicting its traveling-plane asymptotics. Thus \(a\) is a nonzero dipole. Its conormal is a linear form \(c\cdot\omega\). Equation (2) forces \(q\) to vanish on its great circle and to have one weak sign on each open hemisphere. The physical \(q\) depends only on \(x=d\cdot\omega\), by the ball's axial symmetry. If \(c\) were not parallel to \(d\), its great circle would cover an interval of \(x\)-values with positive length, forcing \(q\) to vanish on an open patch. Hence \(c\) is parallel to \(d\), \(q(0)=0\), and all readings on \(-1\le x<0\) must have the same weak sign.

## Three measured latitudes contradict dipole signs

Write \(Q(x)\) for the complex physical pressure of the unit ball at \(k=\kappa\). Its standard partial-wave expansion and Wronskian give
\[
 Q(x)=\frac{-i}{\kappa\cos\kappa}V(x),\qquad
 V(x)=\sum_{n\ge0}(2n+1)i^n
              \frac{P_n(x)}{\widehat j_n+i\widehat y_n},
 \qquad(\widehat j_n,\widehat y_n)=
       (j_n(\kappa),y_n(\kappa))/\cos\kappa .
\]
The computed bounds are
\[
 \begin{split}
         26&<\Im(\overline{V(0)}V(-1))<28,\\
        -10&<\Im(\overline{V(0)}V(-1/2))<-8 .
 \end{split}                                                          \tag{3}
\]
In particular \(Q(0)\ne0\). Up to real scale the only real projection vanishing on the equator is \(\Im(\overline{Q(0)}Q(x))\). It has opposite signs at two southern latitudes by (3), contrary to (2). This proves (1). [Spherical Bessel Wronskian](https://dlmf.nist.gov/10.50) · [Spherical Bessel recurrence](https://dlmf.nist.gov/10.51)

The standalone certificate uses integer outward rounding in units of \(10^{-45}\). It brackets \(\kappa\) between \(4.4934094579\) and \(4.4934094580\) using the Taylor series for \(\sin k-k\cos k\), which decreases on \((\pi,3\pi/2)\) and has its first positive zero there. Because \(\sin\kappa=\kappa\cos\kappa\), the first two orders of the scaled functions are exactly \(1,0\) and \(-1/\kappa,-1-1/\kappa^2\), respectively. The recurrence bounds orders through 17. The certificate checks \(0<\widehat y_{16}<\widehat y_{17}\), after which the successive growth factor is at least five. Together with \(|P_n(x)|\le1\), this gives a geometric-arithmetic tail bound beyond order 16. The checked intervals include that tail. [Run the exact integer check](sphere-dipole-sign-check.js)

For star-shaped \(K_j\), choose a smooth cutoff \(\chi\) that is zero on a common neighborhood of all solids and one off a fixed larger ball. Then \(U_{K_j}-\chi e^{ik_jd_j\cdot x}\) is the outgoing zero-Dirichlet solution driven by a compactly supported uniformly bounded source \(f_j\). Translate coordinates to its star center. The point-star-shaped estimate bounds its local energy \(\|\nabla v_j\|_2^2+k_j^2\|v_j\|_2^2\) by \(4[R^2+(R+1/k_j)^2]\|f_j\|_2^2\) in dimension three. A single reporting radius \(R\) about the moving centers covers the forcing and all shells. This contradicts (1).

For protruding rivals the unit-ball total has no exterior common nodal hypersurface by the sphere theorem, and therefore connected exterior nonzero set. This remains true for the true hosts under exterior Dirichlet Mosco convergence, and implies containment of every matching smooth rival with connected exterior, regardless of its initial extent. The filled inner inclusion is a sufficient condition for this convergence, and is imposed only on the hosts. In the enclosing-ball form spaces, weak limits vanish on each compact inner ball, and every smooth test away from the limiting filled ball is eventually admissible. A touching contained rival shares the whole connected host boundary by same-side contact. Any omitted interior fluid would then be unable to reach infinity through the rival's exterior. Thus a distinct contained rival is strictly buried, including for a rival with several components. [Graham–Pembery–Spence, Theorem 2.5](https://arxiv.org/pdf/1801.08095) · [Sphere-field zero surfaces, §4](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/soft-sphere-all-k.md) · [Exterior-chamber stability](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/mosco-stability-of-nonzero-chambers.md) · [Same-side wall contact](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/cusp.md)

## A criterion for other reference domains and dimensions

Let \(V\) be a connected smooth bounded reference in \(\mathbb R^n\) with connected boundary, \(\mu=\lambda_3(V)\), \(E=\ker(-\Delta_V^D-\mu)\), and \(s=3-N_V^<(\mu)\). Suppose every real \(s\)-dimensional subspace of \(E\) has a common interior zero set of locally zero \(H^1\) capacity. Assume the hosts lie in vanishing outer neighborhoods of \(\bar V\) and converge in exterior Dirichlet Mosco sense. If a sequence of strict matches at \(k_j^2\to\mu,\ d_j\to d\) has even one bounded unit physical phase, there exist \(\phi\in E\setminus\{0\}\) and \(|\alpha|=1\) satisfying on the reference wall
\[
  [\Re(\alpha\,\partial_\nu U_V)]_\pm \le [\partial_\nu\phi]_\pm.
\]
Indeed impose orthogonality to all strictly lower reference modes on the three shell trials, obtaining \(s\) independent saturated limits in \(E\). The capacity cutoff, removability and pressure arguments then apply verbatim. This supplies a sufficient test for the amplification conclusion using only one reference column and the filled-domain spectral space. If the reference and nearby waves also enjoy the exterior chamber condition, uniformly bounded classes of candidate fields are excluded from the full list. The capacity hypothesis is substantial at a simple third eigenvalue, where a lone mode generally has a hypersurface of zeros. For a ball of any dimension at its first dipole it holds because the common interior zero set of two independent dipoles has codimension two. The explicitly checked latitude signs above concern dimension three.

## Why counting alternating points alone fails

In a concentric spherical shell take the positive first radial Dirichlet profile of angular degree \(m\), where \(m\ge3\) is odd, times
\[
       Y(\vartheta,\varphi)=\sin^m\vartheta\cos(m\varphi)
                                  +\delta P_m(\cos\vartheta).
\]
This is an exact shell eigenfunction. Its conormal on the equator has \(2m\) alternating signs because \(P_m(0)=0\). Yet it has exactly two nodal domains for small positive \(\delta\). To check, write \(h(\vartheta)=-\delta P_m(\cos\vartheta)/\sin^m\vartheta\). It increases near each pole, from \(-\infty\) at the north and toward \(+\infty\) at the south. On the remaining fixed compact interval make \(|h|<1\) by taking small \(\delta\). Every positive point connects along its latitude to a meridian \(\cos(m\varphi)=1\), then north to the common positive cap. The negative points connect in the same fashion to the south cap. An independent same-degree mode supplies a companion if desired. These exact modes test the proposed nodal count, without a claim that they give a matched traveling plane. [Stern's construction on the sphere, Bérard and Helffer](https://arxiv.org/abs/1407.5564)

The measured pressure signs in (2) use weak convergence and the signs of a *limiting dipole*, which is extra information beyond the cyclic samples. Without a bound on even one physical shell quadrature, the compact limit used for (2) need not exist at physical normalization. The argument gives (1) and the star-shaped exclusion above, while unrestricted trapping buried rivals are still possible under its estimates.
