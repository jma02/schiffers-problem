# A sound-hard one-wave theorem for an analytic wall with a natural boundary

Fix \(0<\epsilon<1/4\), \(r_*=1/2\), \(A=\log 2\) and \(n_j=2^j\), \(j\ge1\). Take the regular analytic Jordan obstacle defined by the exterior map

\[
 f(t)=t+\epsilon\sum_{j\ge1}n_j^{-2}(r_*/t)^{n_j}.
\]

**Claim.** For all sufficiently small positive frequencies, uniformly in incident direction, this fixed obstacle is identified by one prescribed plane wave among all admissible planar sound-hard \(C^2\) rivals. The inner circle \(|t|=r_*\) is a natural boundary for \(f\). No inner circle from its analytic annulus maps outside the obstacle. This result uses the rate of blowup of second derivatives at the natural boundary.

## Experiment 1. Propagate the low-frequency estimate to the singular end

Set \(t=e^{s+i\theta}\), \(K=|tf'(t)|^2\), \(X=2\cosh s\cos(\theta-\alpha)\), \(\eta_k=k^2(1+|\log k|)^2\), and \(W=U-1-ikX\). Here \(U\) is the total field pulled back by \(f\). The established physical estimate is \(\|W\|_\infty\le C_L\eta_k\) on every fixed compact physical collar \(0\le s\le L\), and \(W_s(0)=0\). Its equation is \(\Delta W=F-k^2KW\), where \(F=-k^2K(1+ikX)\). The outer endpoint trace at any fixed positive \(L\) has \(C^4\) norm \(O_L(\eta_k)\) by interior elliptic estimates on a larger physical collar, since \(K,X\) are smooth with bounded derivatives there. The even physical reflection of \(W\) is used below.

For an angular Fourier coefficient \(a_n(s)\) with designated width \(v(s)\), write \(a^\#_n=\sup_s e^{v(s)|n|}|a_n(s)|\). For the physical reflected coefficient \(K\) choose \(v=A\) on \([-L,L]\). For the continuation coefficient choose \(v=A-\tau\) at \(s=-\tau,\ 0\le\tau\le A\). In both cases, with \(m_\delta(n)=\min(|n|,1/\delta)\), \(0<\delta<1/2\),

\[
 \sum_n K_n^\#\le C,\qquad
 \sum_n m_\delta(n)K_n^\#\le C(1+|\log\delta|).
 \tag{1}
\]

Indeed \(tf'(t)=t-\epsilon\sum n_j^{-1}(r_*/t)^{n_j}\). Its two angular factors in \(K\) are majorized in these weights by sequences supported at \(\pm 1,\pm n_j\), with bounded low coefficients and tails \(C/n_j\). On the physical reflected collar use \(|s|\) in this formula. On the negative collar \(e^{-\tau}\) cancels against the reduced width. The sequences have bounded first truncated moment \(C(1+|\log\delta|)\) since each dyadic frequency below \(1/\delta\) contributes at most a constant and the remaining geometric tail contributes \(O(1)\). Weighted product coefficients are bounded by convolution of the majorants, and \(m_\delta(n+m)\le m_\delta(n)+m_\delta(m)\). This proves (1). The same bounds apply to \(F^\#/k^2\) since multiplication by \(X\) shifts the frequency by one.

On the physical reflected interval choose \(L>A+1\), \(w(s)=(A/L)(L-|s|)\). Set \(h_n^M=\sup_s e^{w(s)\min(|n|,M)}|W_n(s)|\). For \(|n|\ge1\), the Dirichlet Green kernel for \(-\partial_s^2+n^2\) and its boundary harmonic extension give

\[
 h_n^M\le C_L\eta_k(1+|n|)^{-4}
 +\frac{C_L}{n^2}\big(F_n^\#+k^2(K^\#* h^M)_n\big).
 \tag{2}
\]

For the endpoint data one uses \(w(s)\le L-|s|\). For the source, transferring the weight costs at most \(e^{(A/L)|n||s-s'|+A|m|}\) at a convolution shift \(m\); the free kernel absorbs the radial exponential with a positive margin. For \(n=0\) use the physical sup norm. For fixed \(M\) the reflected \(W\) has uniformly bounded angular \(C^4\) norm on the compact collar by smooth boundary elliptic regularity, so all sums below are finite before removing the cutoff. Summing (2), absorbing its \(O(k^2)\) term in the unweighted \(\ell^1\) sum, and then summing after multiplication by \(n^2\), gives

\[
 \sum_n (1+|n|)^2 e^{A|n|}|W_n(0)|\le C_L\eta_k,\qquad W_n'(0)=0.
 \tag{3}
\]

For \(0\le\tau<A\) put \(v=A-\tau\). Apply the scalar mode Duhamel formula about \(s=0\). If \(b_n\) is the supremum over \(\tau\) of

\[
 e^{v|n|}\big((1+|n|)|W_n(-\tau)|+|W_n'(-\tau)|\big),
\]

the free matrix bound \(C_Ae^{|n|(\tau-\sigma)}\) in this norm and integration on an interval of length \(A\) give

\[
 b_n\le C_A(1+|n|)e^{A|n|}|W_n(0)|+
 C_A\big(F_n^\#+k^2(K^\#*d)_n\big),\qquad d_n=b_n/(1+|n|).
 \tag{4}
\]

One may first apply this inequality to the successive Duhamel iterates starting with the initial free solution. The operator on \(\ell^1\) of the majorants has norm \(O(k^2)\) by (1). This constructs the solution, matching its Cauchy data through the wall, with \(\sum b_n\le C\eta_k\). In particular \(\sum |n|d_n\le C\eta_k\).

At \(\tau=A-\delta\), the sum of absolute Fourier coefficients of both \(W_{\theta\theta}\) and \(W_{s\theta}\) is bounded by \(\sum |n|e^{-\delta|n|}b_n\). Bound this in (4) using (3), \(|n|e^{-\delta|n|}\le m_\delta(n)\), subadditivity in its convolution term, (1), and the first moment of \(d\). The equation controls \(W_{ss}\). Consequently the estimates at the inner end are

\[
 \sup_{-A<s\le 0}|\nabla W|\le C\eta_k,\qquad
 |D^2W(-A+\delta,\theta)|\le C\eta_k+C k^2(1+|\log\delta|).
 \tag{5}
\]

The constants are independent of \(\alpha\), \(k\), and \(\delta\) in the indicated small ranges. There is no loss of a positive angular strip in the first-derivative estimate. For the second derivative the logarithmic loss is the part needed next.

**What worked.** At the exact analytic width the sparse derivative coefficients are absolutely summable and their truncated first moment grows only logarithmically. Keeping this moment in the Duhamel formula controls the parameter Hessian at every distance from the inner end.

**Where a simpler estimate failed.** A uniform analytic bound on each strictly smaller cylinder gives no rate as the cylinder approaches the natural boundary. The majorants in (1) quantify that approach.

## Experiment 2. Exclude continuation of an equal-data rival through the inner curve

As proved in the companion audit, \(f\) is bi-Lipschitz on \(|t|\ge r_*\), with derivative bounded above and below, and its inner image \(\Gamma_*\) is a regular \(C^1\) Jordan curve. The open image of \(|t|>r_*\) is its full exterior. Define \(z(s,\theta)=f(e^{s+i\theta})\). At any dyadic angle \(\theta_0/(2\pi)\), all but finitely many terms have \(e^{-in_j\theta_0}=1\), and

\[
 z_{ss}(-A+\delta,\theta_0)
 = e^{-A+\delta+i\theta_0}
   +\epsilon\sum_j e^{-n_j\delta}e^{-in_j\theta_0}.
\]

It follows that \(\liminf_{\delta\downarrow0}|z_{ss}|/|\log\delta|\ge \epsilon/(e\log 2)\): keep the positive terms \(n_j\delta\le1\), losing only finitely many terms at that fixed angle. Holomorphy in \(s+i\theta\) gives \(z_{s\theta}=i z_{ss}\).

Suppose a real \(C^2\) physical function \(v\), in an open neighborhood of \(p=z(-A,\theta_0)\), agrees with \(\Im U\) after pullback on the outer side of the inner curve. The static gradient has

\[
 |\nabla X|^2=4\big(\sinh^2 s+\sin^2(\theta-\alpha)\big),
\]

so is bounded away from zero near \(s=-A\), uniformly in \(\alpha\). By (5) and the upper bound on \(|z_s|\), the chain rule gives \(|\nabla v|\ge c k\) along the radial approach, for all sufficiently small \(k\) independent of \(\alpha\). In the pair of second derivatives \((\partial_{ss},\partial_{s\theta})(v\circ z)\) the terms with one derivative of \(v\) have Euclidean norm \(|\nabla v|\,|z_{ss}|\), since \(z_{ss}\) and \(i z_{ss}\) are perpendicular. The terms containing \(D^2v\) are bounded by a constant depending on the local \(v\) and fixed \(k\). Dividing by \(|\log\delta|\) and taking the lower limit gives at least \(c k\epsilon/(e\log2)\). But (5) and the bounded Hessian of \(kX\) give an upper limit \(C k^2\). Choosing \(k\) small enough gives a contradiction at every dyadic angle. The threshold stays independent of the chosen angle, because the finite prefix there disappears in the limit. Dyadic angles are dense.

Let \(D'\) have the same hard far field. Fixed-shape low-frequency phase exclusion gives \(D'\subseteq D\). Its connected exterior \(E'\) cannot meet \(\Gamma_*\). If it did, an open path in \(E'\) from infinity to a point on the curve first contacts \(\Gamma_*\) at an interior point of \(E'\). A sufficiently small local patch on the exterior side of this \(C^1\) curve is path connected, meets the path, and is contained in \(E'\). On that patch the actual rival field equals the field continued along the first part of the path by unique continuation. The patch's boundary curve contains a dyadic image, where the rival field is analytic and the preceding Hessian contradiction applies. Hence \(E'\) is entirely in the exterior of \(\Gamma_*\), and there is global agreement between the two fields throughout \(E'\) by ordinary unique continuation on that connected set.

Choose a boundary maximum of \(\Im u'\) on any component of \(\partial D'\). At this point both physical first derivatives vanish by the trace extremum and Neumann conditions. Approach it through \(E'\). In the region near \(\Gamma_*\) the pullback gradient stays bounded below by \(ck\) by (5), so the boundary maximum cannot lie there. On the compact remaining parameter cylinder the original saddle argument of \(\texttt{critical-wall-extrema.md}\) places every critical point on the true wall, since \(\Im U/k\to X\) in \(C^2\) on interior compact sets and \(U_s=0\) exactly at \(s=0\). Therefore the true and rival walls touch. Nesting, the planar hard-contact theorem, and connectedness of the rival exterior give equality. The empty rival would require the original plane wave to have zero normal derivative all around the nonempty true obstacle and is excluded at a directional support point.

**What worked.** The same natural boundary that prevents lifting arbitrary rival extrema also forces a physical derivative singularity for small nonzero \(k\). Dense singular points prevent even a small patch of a rival exterior from crossing the inner curve.

**Where it stops.** This proof relies on a regular inner image, the endpoint absolute-summability and truncated-moment estimates, and a dense set of rays with a matching logarithmic lower bound in \(z_{ss}\). Arbitrary analytic obstacles need not admit these estimates. The threshold is shape dependent; no explicit numerical frequency follows here.

## Experiment 3. Perturb an arbitrary analytic reference wall

Let \(g(t)=at+a_0+O(1/t)\), \(a>0\), be the regular normalized exterior map of any prescribed analytic Jordan obstacle, holomorphic and univalent on some \(|t|>r_0\), \(r_0<1\). Such an exterior collar exists by analytic continuation through the regular boundary and compactness. Choose \(r_0<r<1\). Fix positive constants \(m\le M\) and any real sequence \(m\le c_j\le M\). Form

\[
 f_\epsilon(t)=g(t)+\epsilon\sum_{j\ge1}c_j n_j^{-2}(r/t)^{n_j},\qquad n_j=2^j .
\]

For every sufficiently small fixed \(\epsilon>0\), the resulting true wall has the same one-wave low-frequency uniqueness property. Moreover its map and physical static potential have a natural boundary at the corresponding inner curve, so it falls outside the previous inner-contour class.

Indeed the injective \(g\) is globally lower Lipschitz on the closed exterior \(|t|\ge r\). A sequence of divided differences tending to zero cannot have bounded distinct limits by injectivity, nor a common finite limit by nonvanishing derivative. If at least one argument escapes to infinity use the exterior affine asymptotic when just one does, and the convergent Laurent expansion with inverse-power difference bounds when both do. The perturbation is \((\epsilon M/r)\)-Lipschitz there. Choosing it smaller than the preceding bound preserves global univalence and regularity up to the inner curve.

Use \(A=-\log r\) throughout the proof. The analytic margin \(r_0<r\) gives the two angular factors of \(|tg'|^2\), or individually \(tg'\) and its conjugate, exponentially summable coefficient majorants with full first moment on each of the physical and negative collars at the required endpoint widths. Adding the tails \(C/n_j\) proves (1) for \(K=|tf_\epsilon'|^2\). The bounded contribution of \(g\) to \(z_{ss}\) at the inner end leaves the dyadic lower divergence bound \(\epsilon m/(e\log 2)\) unchanged. After translation and incidence phase normalization the coefficient \(X\) in (5) picks up the leading factor \(a\) and still has just its two saddles. All subsequent estimates and the exclusion of contact with the singular inner curve proceed as before.

For the static natural boundary, the divergent second derivatives at dense dyadic angles again rule out analytic extension of \(f_\epsilon\) across any arc. Local inversion of \(P(t)=a(e^{-i\alpha}t+e^{i\alpha}/t)\) then rules out harmonic extension of the physical static potential across its inner curve as in the companion audit.

**What worked.** The singular additive tail can be imposed arbitrarily near any fixed regular analytic reference wall. Taking \(\epsilon\downarrow0\) gives convergence to that reference wall in every fixed \(C^q\) norm on the unit circle. The coefficients \(c_j\) may vary independently within the stated deterministic interval.

**Where it stops.** This deformation proves the theorem for each perturbed wall. It gives no lower bound on separation of its scattering data from all rivals that persists upon taking \(\epsilon\downarrow0\). Hence the limiting unperturbed analytic wall does not inherit uniqueness from this argument alone.
