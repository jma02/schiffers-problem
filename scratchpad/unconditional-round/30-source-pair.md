# The cost of moving the exact one-plane source to an inner surface

Let \(F\) denote one complex far-field column at the prescribed \(k,d\), normalized so that an outgoing single layer with finite complex source measure \(\mu\) has column

\[
                       F(\omega)=\int e^{-ik\omega\cdot y}\,d\mu(y).
\]

Equivalently divide the usual outgoing amplitude by the far coefficient of the fundamental solution with pole at zero. For a true soft solid \(K\) the zero extension of its total field has source \(-\partial_\nu U_K\,dS\) for \(-\Delta-k^2\), with \(\nu\) directed into fluid. Differences of measures representing the same \(F\) are exactly nonradiating. We obtain a test for which of these measures could be an actual soft-wall charge. The measurements throughout consist of one incidence at one frequency.

## A physical upper bound and a dual lower bound

Take bounded smooth domains \(Q\Subset\Omega\) with connected exteriors and a real solution \(w>0\) of \((\Delta+k^2)w=0\) on \(\overline\Omega\), smooth there. Write \(Q\) as the closed support constraint when taking measures or capacity. A positive solution on the whole closure is an additional assumption on this outer region. For instance \(w=\cos(k e\cdot(x-x_0))\) works on any compact region strictly between its consecutive zero planes, with unrestricted transverse length.

Let \(G\) be the total trace on \(\partial\Omega\) of the incident plane plus the outgoing continuation from the given column. Every compatible \(K\subset\overline Q\) must supply this continuation in the exterior of \(\overline Q\). A failure of continuation there already excludes such a support. Define

\[
 \mathcal M_w(Q;F)=
 \inf_{\substack{\operatorname{supp}\mu\subset\overline Q\\
                  \widehat\mu(k\,\cdot)=F}}\int w\,d|\mu|.
\]

Every \(C^2\) sound-soft generator \(K\subset\overline Q\) must satisfy

\[
 \boxed{\quad
 \mathcal M_w(Q;F)\ \le\ \int_{\partial K} w|\partial_\nu U_K|\,dS
 \ \le\ \|G/w\|_{L^\infty(\partial\Omega)}
             \operatorname{cap}_{w^2}(\overline Q;\Omega).
 \quad}                                                               \tag{1}
\]

Here the condenser capacity is the minimum of \(\int_\Omega w^2|\nabla p|^2\) for \(p=0\) on \(\overline Q\) and \(p=1\) on \(\partial\Omega\), in the Dirichlet variational sense. To prove (1), first use the condenser of \(K\), with minimizer \(p_K\). In \(\Omega\setminus K\) the quotient \(U_K/w\) solves \(\operatorname{div}(w^2\nabla(U_K/w))=0\). Every real projection is bounded above by \(\|G/w\|_\infty p_K\), by comparison at both boundaries. At each point of \(\partial K\) choose the projection giving the magnitude of the normal derivative there. Taking the one-sided derivative from the common zero gives \(w|\partial_\nu U_K|\le \|G/w\|_\infty w^2\partial_\nu p_K\). The integral of \(w^2\partial_\nu p_K\) on the inner boundary equals the condenser energy by flux conservation and integration by parts. Monotonicity in the inner conductor gives (1). This comparison permits any number and shape of the smooth components of \(K\). The proof uses the zero trace at the physical wall. [Related subcritical conormal comparisons](../../Schiffer_Ansh/scratchpad/nested-gaussian-pressure.md) · [Equivalent-source enclosure by a potential majorant](../../Schiffer_Ansh/scratchpad/soft-equivalent-source-capacity.md)

A sharper upper bound uses the distribution of the guard amplitude. Write \(p_Q\) for the analogous condenser potential of \(\overline Q\), and let \(\nu_\Omega\) point out of \(\Omega\). Then

\[
  \int_{\partial K} w|\partial_\nu U_K|\,dS
     \le \int_{\partial\Omega} \frac{|G|}{w}\,
                         w^2\partial_{\nu_\Omega}p_Q\,dS .             \tag{1a}
\]

For the proof, extend \(|G|/w\) by the weighted harmonic equation with zero value on \(K\), calling the solution \(b_K\). The earlier comparison bounds \(w|\partial_\nu U_K|\) by \(w^2\partial_\nu b_K\) there. Green's identity with \(1-p_K\) gives \(\int_{\partial K}w^2\partial_\nu b_K=\int_{\partial\Omega}(|G|/w)w^2\partial_{\nu_\Omega}p_K\). Since \(p_K\ge p_Q\) on \(\Omega\setminus\overline Q\) and both equal one on the guard, their outward derivatives satisfy \(\partial_{\nu_\Omega}p_K\le\partial_{\nu_\Omega}p_Q\). This proves (1a). Continuous nonsmooth guard amplitudes follow by uniform approximation from above by smooth data.

The left side of (1) is the supremum from **finite receiver tests**

\[
 \mathcal M_w(Q;F)=
 \sup\left\{\left|\sum_j c_j F(\omega_j)\right|:
       \left|\sum_j c_j e^{-ik\omega_j\cdot y}\right|\le w(y)
                    \quad(y\in\overline Q)\right\}.                    \tag{2}
\]

Indeed the measurements prescribe a linear functional on the span of those plane traces with norm \(\|f/w\|_\infty\). If a relation on \(\overline Q\) violates its prescribed value, the supremum is infinite. Otherwise a finite norm gives a norm-preserving extension to continuous functions, represented by a complex measure with weighted variation equal to that norm. Conversely every representing measure bounds the supremum. Once the guard-trace bound in (1) is known, finitely many outgoing directions from the prescribed incident plane witness any strict violation. Determining the guard trace by continuation generally uses the full column. The test coefficients can depend on the data and the proposed enclosure.

There is an exact single-layer implementation of (2) on \(\partial Q\). For each \(y\in Q\) the interior Dirichlet Poisson measure for \(\Delta+k^2\) is positive, as follows from the same conductivity transformation. It reproduces every plane trace and \(w\) from their boundary values. Sweep any representing \(\mu\) to \(\partial Q\) using these measures, retaining boundary masses without change. The weighted variation of the swept measure is at most \(\int w\,d|\mu|\), since each point measure sweeps to weighted mass exactly \(w(y)\). There is at most one boundary representative. In fact the plane traces uniformly span a dense subspace of \(C(\partial Q)\): if a finite boundary measure annihilates all of them, its outgoing potential vanishes outside by Rellich. Equivalently, for any smooth forcing supported in the exterior, its outgoing volume potential pairs to zero against this measure. To check density without a boundary regularity assumption on the measure, apply the interior Dirichlet Green representation as follows. For a smooth boundary datum \(f\), its interior Helmholtz solution \(v\) is smooth up to the smooth boundary and extends to a compactly supported \(C^2\) function equal to \(v\) on \(\overline Q\). Applying \(-\Delta-k^2\) gives a bounded continuous source zero throughout \(Q\), and the free outgoing potential of this source equals the compact extension. The reciprocity pairing with the zero-exterior potential of the putative boundary measure vanishes. Fubini applies by local integrability of the fundamental solution uniformly over compact sets of translated poles. Thus the measure annihilates all smooth data \(f\), hence is zero. In particular whenever a boundary representative \(\eta\) exists, \(\mathcal M_w=\int_{\partial Q}w\,d|\eta|\). With smooth Cauchy data continued to \(\partial Q\), \(\eta\) is the normal derivative jump obtained by solving the interior Dirichlet problem with the continued scattered trace. All these statements concern ordinary finite measures.

## The optimal cost for an actual disk column

In dimension two use \(\Phi_k=(i/4)H_0^{(1)}(k|x|)\). Let \(F_b\) be the normalized far column of a soft disk of radius \(b>0\) centered at zero for any unit-amplitude traveling plane. Let \(M(a)\) be the infimum of the **unweighted** total variation over all measures supported in the filled concentric radius-\(a\) disk that produce \(F_b\). The support can be arbitrarily smaller than the native wall. As \(a\downarrow0\), put \(z=kb^2/(2a)\). Then

\[
              M(a)=(1+o(1))\,8\pi\sqrt{\frac{z}{2\pi}}\,e^z .          \tag{3}
\]

In particular an exact smooth source on each sufficiently small inner circle cancels the *whole* physical outer far field when its sign is reversed. It reproduces every evanescent direction obtained by holomorphic continuation of the on-shell far field as well. Result (3) bounds even arbitrary complex volume measures in the prescribed support.

Rotate coordinates so the incident direction has angle zero. Write the circular representative as \(g_a(\phi)\,d\phi/(2\pi)\), with coefficients \(g_m\) for \(e^{im\phi}\). For \(ka<j_{0,1}\), none of the \(J_{|m|}(ka)\) vanish. Comparing the outgoing cylindrical coefficients in the disk solution and in the single-layer addition theorem gives

\[
            g_m=4i\,i^{|m|}
             \frac{J_{|m|}(kb)}{J_{|m|}(ka)H_{|m|}^{(1)}(kb)} .
                                                                        \tag{4}
\]

Indeed the scattered wave coefficient multiplying \(H_{|m|}^{(1)}(kr)e^{im\theta}\) is \(-i^{|m|}J_{|m|}(kb)/H_{|m|}^{(1)}(kb)\). The layer coefficient is \(iJ_{|m|}(ka)g_m/4\). For fixed \(a\) these source coefficients decay factorially, giving an analytic density and exact equality in the far exterior. [Bessel addition theorems](https://dlmf.nist.gov/10.23) · [Large-order Bessel and Hankel expansions](https://dlmf.nist.gov/10.19)

For \(m\ge1\), (4) has leading term \(-4\pi i^m m z^m/m!\) with relative error \(O_{kb}(1/m)\) for all sufficiently large \(m\), uniformly for sufficiently small \(a\). The power series gives \(J_m(x)=(x/2)^m(1+O(1/m))/m!\) uniformly on bounded positive arguments, including arguments tending to zero. The fixed-\(kb\) leading singular term in \(H_m^{(1)}(kb)\) is \(-i(m-1)!(2/(kb))^m/\pi\), with the same relative error. Contributions of the finitely many remaining terms grow at most polynomially in \(z\). The sum of the absolute errors of the remaining coefficients is \(O_{kb}(e^z)\), using \(\sum z^m/m!=e^z\). [Bessel series](https://dlmf.nist.gov/10.2) · [Integer-order Neumann series](https://dlmf.nist.gov/10.8)

Writing \(\alpha_\pm=\pi/2\pm\phi\), the leading density is consequently

\[
     -4\pi z\left(e^{i\alpha_+}e^{z e^{i\alpha_+}}
                       +e^{i\alpha_-}e^{z e^{i\alpha_-}}\right).
\]

Each term inside parentheses has mean absolute value \(I_0(z)\). At each \(\phi\) the smaller absolute value is at most one since \(\cos\alpha_+=-\cos\alpha_-\). Hence the mean absolute value of their sum differs from \(2I_0(z)\) by at most two. Together with the coefficient-error bound and \(I_0(z)\sim e^z/\sqrt{2\pi z}\), this proves \(\int|g_a|\,d\phi/(2\pi)\sim8\pi\sqrt{z/(2\pi)}e^z\). The two large contributions concentrate near opposite transverse directions. [Integral for \(I_0\)](https://dlmf.nist.gov/10.32) · [Large-argument asymptotic](https://dlmf.nist.gov/10.40.i)

Choosing \(w(r)=J_0(kr)\) in the disk, its value on the wall is \(J_0(ka)\) and its maximum inside is one. The positive sweep and uniqueness on the circle give

\[
     J_0(ka)\int|g_a|\,\frac{d\phi}{2\pi}
        \ \le\ M(a)\ \le\ \int|g_a|\,\frac{d\phi}{2\pi}.
\]

This proves (3) over all measures, including those supported away from the inner circle.

## Comparison with an inner sound-soft charge

For this same measured column choose a fixed \(0<R<\min(b,j_{0,1}/k)\) and take \(\Omega=B_R\), \(Q=B_a\), \(w(r)=J_0(kr)\). The disk partial-wave expansion of the exterior solution converges on every compact punctured annulus, including the guard \(\partial B_R\): at each fixed positive radius the scattered coefficients are bounded by a constant times \(C^m/m!\) using the large-order formulas above. Thus \(\|G/w\|_{\infty,\partial B_R}\) is fixed as \(a\downarrow0\). The radial condenser equation gives

\[
       \operatorname{cap}_{w^2}(\overline B_a;B_R)
          =\frac{2\pi}{\displaystyle\int_a^R \frac{dr}{rJ_0(kr)^2}}
          =O\!\left(\frac1{\log(R/a)}\right).
\]

The exact weighted source cost on the left of (1) is \(J_0(ka)\int |g_a|\,d\phi/(2\pi)\), with the exponential growth in (3). Therefore (1) excludes **every** soft solid in every sufficiently small concentric trial disk, independently of its geometry and number of components, even though its containing circle carries an exact single-layer representation of the data. Disk uniqueness itself is already known. This example quantifies why complex on-shell source support, an exact nonradiating difference on two surfaces, and an actual soft-wall charge are different tests. For a general proposed support, a measured source cost exceeding the capacity bound excludes every candidate in it. Excluding all nested pairs would require an argument that also covers arbitrary enclosing regions and cases where the measured cost meets the bound. [Earlier on-shell cancellation and off-shell derivatives](20-source-cancellation.md)
