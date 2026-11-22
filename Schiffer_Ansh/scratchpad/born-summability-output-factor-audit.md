# Operator-norm Born summation and a sharp uniform bound through shell resonances

Let \(\Gamma=\partial D\) be a fixed smooth closed outer soft wall, \(K\Subset D\) an inner soft obstacle with disjoint smooth wall, and \(q>0\) a smooth real weight. Use the notation of the [distorted Born identity](soft-nested-distorted-born-and-single-wave-stopping.md): \(M_K\) is the trace on \(\Gamma\) of the outgoing single layer in the exterior of \(K\), \(A=q^{1/2}M_Kq^{1/2}\), \(C\) the corresponding far map after multiplying the density by \(q^{1/2}\), and \(h=q^{1/2}U_K|_\Gamma\). Use unit far-flux normalization \(\Im A=kC^*C\). Let \(w\in C^\infty([0,1])\) be one near zero and zero near one. Set

\[
\mathcal B_T=i\int_0^T w(s/T)C e^{isA}\,ds .
\]

At each fixed positive frequency this integral, or its order-\(N\) truncated Born polynomial with \(T\) proportional to a sufficiently small multiple of \(N\), converges superalgebraically in **operator norm** for arbitrary \(L^2(\Gamma)\) boundary inputs, including at a shell eigenfrequency. The operator limit there contains a finite-rank kernel projection specified below. For the physical plane-wave input it is exactly \(F_D-F_K\). A separate rate \(O(T^{-1})\) for the physical input holds **uniformly over all buried \(K\)**, the incident direction, and compact positive frequency bands, with fixed \(D,q\). The rate on frequency bands containing a resonance is sharp.

## 1. Audit of the input inverse method

The free outgoing single layer on a smooth hypersurface is an elliptic pseudodifferential operator of order \(-1\). The background correction has a smooth kernel on \(\Gamma\times\Gamma\) by the positive distance from \(K\). The strictly positive weight preserves ellipticity, so \(A:H^s\to H^{s+1}\) is Fredholm on every real Sobolev level. Its distributional adjoint nullspace is smooth by elliptic regularity. The flux identity and uniqueness of the exterior Dirichlet problem give \(\ker A=\ker A^*=\ker C\). In particular the orthogonal complement reduces \(A\); write \(P\) for the smooth finite-rank orthogonal kernel projection. The dual compatibility for each range is exactly orthogonality to this same nullspace; its members are smooth regardless of the Sobolev dual in which they are tested. Thus \(B=A+P:H^s\to H^{s+1}\) is an isomorphism. Every smooth compatible \(h\) has projected smooth inverse iterates \(v_m=B^{-(m+1)}h\), \(A^{m+1}v_m=h\). Physical compatibility follows by shell Green's identity or by §3's explicit density.

The semigroup \(e^{isA}\) is contractive, and
\(\int_0^\infty\|Ce^{isA}v\|^2 ds\le\|v\|^2/(2k)\) by differentiating its squared norm. Integrating by parts \(m+1\) times in \(\mathcal B_T h\) gives the leading term \(-CA^mv_m\) and a remainder of norm at most

\[
\frac{\|w^{(m+1)}\|_2\,\|v_m\|}{\sqrt{2k}\,T^{m+1/2}} .
\]

There is no missing initial term because only \(w(0)\), and none of its positive derivatives, are nonzero at zero. This proves the proposed bound including its sign and normalization.

## 2. A stronger output factorization

Let \(Z\) be the outgoing exterior-\(D\) Dirichlet-to-far-field operator composed on the boundary with \(q^{-1/2}\). A radiating layer with weighted density has exterior Dirichlet data \(q^{-1/2}A\rho\), so **\(C=ZA\)**. The kernel of \(Z\) is smooth on the product of \(\Gamma\) and the receiver sphere. One description uses the conormal of the exterior-\(D\) total field for the reciprocal direction by Green's identity. Hence \(Z:H^{-m}(\Gamma)\to H^\ell(S^{D-1})\) is bounded for every pair of fixed nonnegative integers \(m,\ell\). For a fixed smooth \(D,q\) these maps are locally bounded in \(k>0\).

Put \(\widetilde Z=Z(I-P)\). Since \(B^{-m}:L^2\to H^{-m}\) is bounded and \(P\) is smoothing, \(Z_m=\widetilde ZB^{-m}:L^2\to H^\ell\) is bounded. The identity \(B^m(I-P)=A^m\) for \(m\ge1\) yields \(Z_m A^m=\widetilde Z\); for \(m=0\) use \(Z_0=\widetilde Z\). Integrating once using \(C=\widetilde Z A\) gives

\[
\mathcal B_T+\widetilde Z=-\int_0^1 w'(u)\widetilde Z e^{iTuA}\,du .
\]

Now substitute \(Z_m A^m\) and integrate \(m\) additional times. Contractivity gives the all-input operator estimate

\[
\|\mathcal B_T+\widetilde Z\|_{L^2\to H^\ell}
\le \frac{\|w^{(m+1)}\|_{L^1(0,1)}\,\|Z_m\|_{L^2\to H^\ell}}{T^m} .
\]

The projected limit is necessary at resonance: \(\mathcal B_T P=0\) always, whereas \(ZP\) can be nonzero. On a compact frequency band free from shell Dirichlet eigenvalues, \(P=0\) and the Sobolev inverses of \(A(k)\) are uniformly bounded by continuity, giving the all-order estimate uniformly there.

The \(N\)-term Taylor approximation \(\sum_{j=0}^{N-1}(isA)^j/j!\) of the contraction has operator remainder at most \((s\|A\|)^N/N!\) by its integral Taylor remainder with \(e^{itA}\). Its integrated error is at most

\[
\|C\|_{L^2\to H^\ell}\;
T\,\frac{(T\|A\|)^N}{N!}\int_0^1 |w(u)|u^N\,du .
\]

Thus for fixed geometry and frequency \(T=N/(2e\|A\|)\) makes this truncation error exponentially small up to polynomial factors, while the semigroup error decays to every algebraic order in \(N\). The estimates are in exact arithmetic and do not assert noise-stable recovery of arbitrarily high Born coefficients.

## 3. Uniform physical estimate independent of the buried obstacle

Let \(v=q^{-1/2}\partial_{\nu_D}U_D\) from the known outer model. Gluing \(U_K\) in \(D\setminus K\) to \(U_K-U_D\) outside \(D\) gives the radiating layer with derivative jump \(\partial_{\nu_D}U_D\), so \(A v=h\) and \(-Cv=F_D-F_K\), with no projection needed. This exact \(K\)-independent preimage is also used in [the passive shell calculation](soft-passive-shell-single-column-and-hidden-screen.md). Use one integration by parts as in §1, then replace \(C\) by \(ZA\) and integrate once more. The endpoints vanish since \(w'\) vanishes there. This yields, in any fixed angular \(H^\ell\) norm,

\[
\|\mathcal B_T h-(F_D-F_K)\|_{H^\ell}
\le \frac{\|Z\|_{L^2\to H^\ell}\ \|w''\|_1\ \|q^{-1/2}\partial_{\nu_D}U_D\|_2}{T}.
\]

All three factors are independent of the inner geometry, separation, shell spectrum and trapping. For fixed \(D,q\), the bound is uniform for all \(d\) and \(k\) in any compact subset of \((0,\infty)\). The term-by-term polynomial truncation above still involves \(\|A_K\|\); its uniformity over arbitrary \(K\) does not follow from this argument. With \(v_m\) as in §1, the identical output factorization improves its fixed-\(k\) input-dependent remainder to \(\|Z\|\|w^{(m+2)}\|_1\|v_m\|/T^{m+1}\).

There is also a one-passive-reading version. For a transmitted coating of strength \(-iTq\) let \(R_T=(I-iTA)^{-1}\); the [passive shell identity](soft-passive-shell-single-column-and-hidden-screen.md) gives \(F_{\rm coat}-F_D=CR_Tv\). Accretivity of \(-iA\) gives \(\|I-R_T\|\le1\) by expanding the contraction resolvent identity, so \(ZA R_T=Z(R_T-I)/(iT)\) yields the uniform bound \(\|F_{\rm coat}-F_D\|_{H^\ell}\le\|Z\|\|v\|/T\). This coating comparison refers to a modified configuration.

## 4. A sharpness check at an actual shell resonance

In three dimensions choose concentric inner and outer radii \(b<a\), \(q=1\), and any fixed traveling incidence. The physical spherical mean of the trace is \(h_0=e^{-ikb}\sin(k(a-b))/(ka)\). The scalar eigenvalue of \(A\) on constant densities is

\[
\alpha(k)=\frac{e^{ik(a-b)}\sin(k(a-b))}{k}.
\]

Indeed the inside layer is proportional to \(\sin(k(r-b))/r\), the exterior layer to \(e^{ikr}/r\), and the inward-minus-outward derivative on \(r=a\) is one. Its exterior far map on constants is \(C_0=a e^{-ika}\alpha(k)\). For \(k\ne k_0=j\pi/(a-b)\) close to \(k_0\), the projected preimage is \(v_0=h_0/\alpha=e^{-ika}/a\); the next projected preimage is \(v_0/\alpha\), which diverges as \(k\to k_0\). Exactly at resonance the monopole of the projected preimage vanishes.

For the physical input the scalar remainder is exactly \(-C_0 v_0\int_0^1w'(u)e^{iT\alpha(k)u}\,du\), using the smooth unprojected \(v_0\) formula. Set \(k=k_0+\xi/T\) with fixed sufficiently small real \(\xi\ne0\). Then \(T\alpha(k)\to(a-b)\xi/k_0\). The integral has nonzero limit for \(\xi\) small, because \(\int_0^1w'=-1\). Hence \(T\) times the absolute monopole error has a strictly positive limit. This excludes uniform \(o(T^{-1})\) physical convergence on such a band even for analytic, concentric, nontrapping wall models. On arbitrary unprojected inputs, operator convergence cannot even be uniform across this resonance: \(Z(I-P(k))\) jumps on the constant density while the approximants depend continuously on \(k\).

## 5. Uniform polynomial degree for all star-shaped buried obstacles

When every inner \(K\) is star-shaped about some \(c\in K\), possibly on its boundary, the finite \(N\) approximation also has a uniform \(O(N^{-1})\) error over all these inner geometries. No positive lower bound on \((x-c)\cdot\nu\), the inner inradius, wall separation, or uniform Lipschitz atlas is needed. Choose \(R>\operatorname{diam}D+2\) so a fixed collar of \(\Gamma\) lies in every \(B_R(c)\). Write \(V_R\) for the energy space in \(B_R(c)\setminus K\) with the homogeneous inner Dirichlet condition, outer exact spherical radiation form, and squared norm \(\|\nabla u\|^2+k^2\|u\|^2\).

In two and three dimensions Chandler-Wilde and Monk's Corollary 3.9 gives the variational estimate for arbitrary loads in \(V_R^*\). In every dimension \(n\ge2\), Chandler-Wilde and Sadeghi's Theorem 1.2 gives the underlying \(L^2\)-load estimate with the same uniform constant \(k\|u\|_{V_R}\le(n-1+2\sqrt2 kR)\|f\|_2\), and their Lemma A.2 gives \(\Re\langle\Lambda_{B_R}^{+}u,u\rangle\le0\). The former authors' Lemma 3.4 lifts this by a dimension-independent argument to

\[
\|u\|_{V_R}\le [1+2(n-1+2\sqrt2 kR)]\|G\|_{V_R^*}.
\]

For clarity add \(2k^2(u,v)\) to the variational form to obtain a coercive form with coercivity constant one. Its response \(u_0\) to \(G\) has \(\|u_0\|_{V_R}\le\|G\|_{V_R^*}\); the correction solves the original outgoing problem with \(L^2\) source \(2k^2u_0\), bounded as just stated. [Chandler-Wilde–Monk, Lemmas 3.3–3.4 and Corollary 3.9](https://www.personal.rdg.ac.uk/~sms03snc/monk_bounded_submitted.pdf) · [Chandler-Wilde–Sadeghi, Theorem 1.2 and Lemma A.2](https://arxiv.org/html/2508.16958v1)

Zero extension through the Dirichlet solid on the fixed collar and a fixed cutoff there give \(\|v|_{\Gamma}\|_2\le C_{\rm tr}\|v\|_{V_R}\) by the ordinary fixed-wall trace inequality, independent of the shape, star center and separation. The distributional surface load \(G(v)=\int_\Gamma q^{1/2}\rho\,\bar v\) therefore costs at most \(C_{\rm tr}\|q\|_\infty^{1/2}\|\rho\|_2\). Applying the estimate to the layer and then taking its same fixed trace bounds \(\|A_K\|\le M\) uniformly. Further, \(\|C_K\|\le\|Z\|M\) and \(\|h_K\|\le M\|q^{-1/2}\partial_\nu U_D\|\) by the exact factorizations. Taking \(T=N/(2eM)\) in §§2–3 gives the claimed uniform polynomial-in-degree endpoint error with exponentially small Taylor remainder. All constants stay bounded on compact positive frequency bands. If the inner arrays have only separate componentwise star centers, they need a separate resolvent estimate; a single common center is the hypothesis used here.

## 6. A threshold without any geometric restriction on the inner wall

For \(k^2<\lambda_1(D)\) the same uniform finite-\(N\) result holds for arbitrary buried soft \(K\), without a star center or a common free collar. To prove the needed uniform variational bound take a fixed smooth enclosing ball \(B\), and suppose a sequence of interior geometries violates it. Normalize the zero-extended outgoing solutions \(u_j\) to unit energy norm in \(B\), while their loads tend to zero in their respective dual energy spaces. Frequencies may vary over a compact positive band with squared supremum below \(\lambda_1(D)\); pass to \(k_j\to k_*\). The zero extensions converge subsequentially weakly in \(H^1(B)\), strongly in \(L^2(B)\), and their outer sphere traces converge weakly in \(H^{1/2}\). Testing the forms by \(u_j\) shows the imaginary outgoing spherical DtN forms tend to zero. This positive continuous form is weakly lower semicontinuous, and depends continuously on \(k>0\); hence the limiting sphere trace has zero radiation and is zero by Rellich. On the fixed exterior \(B\setminus\overline D\) the weak equation passes to the limit with the exact outer DtN condition, giving zero exterior conormal and therefore zero solution there. The limit \(u\) belongs to \(H_0^1(D)\).

The real spherical DtN form is nonpositive in all dimensions, so the same energy tests imply \(\|\nabla u_j\|_2^2\le k_j^2\|u_j\|_2^2+o(1)\). Normalization and strong \(L^2\) convergence make \(u\ne0\), and lower semicontinuity gives \(\|\nabla u\|_2^2\le k_*^2\|u\|_2^2\), contradicting the assumed ground-state gap. Thus the required bound is finite regardless of any variations in the inner walls; the fixed trace and polynomial step of §5 apply unchanged. Connectedness of the exterior of \(D\) is used to continue the outer zero. This compactness proof gives no numerical value for the uniform resolvent bound.

With a common positive free collar inside \(\Gamma\), the uniform trace response can also be read directly from [the second-guard theorem](one-wave-second-guard-threshold.md) when \(k^2<\lambda_2(D)\): its rank-one elimination bounds the trace for every load in \(H^{-1/2}(\Gamma)\), and placing the surface layer source on that reporting wall is exactly such a load. Its assumptions on the guard and its collar must be retained. By contrast, in the [sharp superdirectivity example](sharp-second-threshold-superdirectivity.md) for a three-dimensional ball at the second threshold, there are smooth buried \(K_j\) with an unbounded fixed-direction physical far amplitude. Since \(F_D-F_{K_j}=-ZA_{K_j}v\), with \(v\) fixed and \(Z:L^2\to C^0\) bounded, the operator norms \(\|A_{K_j}\|\) must be unbounded. Boundedness of those norms cannot be used for a general arbitrary-high-frequency uniform truncation.

**What worked.** Observing the outgoing far pattern supplies one single-layer factor and arbitrarily many further inverse powers on its compatible output side. The outer conormal supplies a uniformly bounded exact physical input preimage independent of the inner obstacle. These two separate mechanisms distinguish fixed-frequency operator convergence from frequency-uniform physical convergence.

**Where it stops.** These sums use the distorted Born coefficients for the exact inner background. They cannot compute those coefficients from the original single far column by themselves. Zero endpoint difference at a genuine enclosing nodal wall remains possible in the algebra; the summability result resolves an approximation question, not that geometric ambiguity.
