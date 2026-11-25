# Uniform boundary Born accuracy and finite prolate stopping tests for buried obstacles

Let \(D\) be a known smooth three-dimensional outer Dirichlet obstacle, \(k>0\), \(q>0\) a smooth weight on its wall \(\Gamma\), and \(d\) the one prescribed incident plane. Write \(A_K,C_K,h_K,Z\) for the weighted boundary layer, its radiating amplitude, the weighted native trace, and the weighted outer Dirichlet-to-far map of the [tapered boundary series](tapered-boundary-born-dirichlet-endpoint.md). Identify \(Z\) on both \(L^2\) and smooth traces using the same kernel. There is a physical preimage \(v_D=q^{-1/2}\partial_\nu U_D\), independent of \(K\), so
\[
 h_K=A_K v_D,\qquad C_K=Z A_K,\qquad F_D-F_K=-Zh_K .
\]

For a strictly buried smooth obstacle \(K\) star-shaped about *any* center in it, there are constants \(L,H\) depending on the reporting wall, wave number and weight, independent of the center or the shape of \(K\), such that
\[
 \|A_K\|_{L^2(\Gamma)\to H^{1/2}(\Gamma)}\le L,\qquad
 \|h_K\|_{H^{1/2}(\Gamma)}\le H=L\|v_D\|_{L^2}.
\]
This holds without a fixed inner clearance or curvature/inner-radius bound. Take a large ball about the star center containing a fixed neighborhood of \(D\); its radius can be fixed independently of the center. A surface density \(\sqrt q\rho\) is a bounded variational source on the local Dirichlet energy space, with norm at most a fixed multiple of \(\|\rho\|_2\), by zero extension through \(K\), a cutoff and the trace estimate on the fixed smooth \(\Gamma\). For this source the outgoing star-shaped obstacle estimate bounds the local energy by a common multiple of the source norm. Zero extension and the same fixed-wall trace estimate on the solution give the claimed \(H^{1/2}\) bound. The estimate is uniform over a compact positive frequency band. [Chandler-Wilde and Monk, variational inf-sup estimate](https://www.personal.rdg.ac.uk/~sms03snc/monk_bounded_submitted.pdf) · [Chandler-Wilde and Sadeghi, Theorem 1.2](https://arxiv.org/html/2508.16958v1#S1.Thmtheorem2) · [Independent resolution and limits of the shape-uniform estimate](born-summability-output-factor-audit.md)

## All shapes in the star-shaped class at once

Take any \(M>0\) bounding \(\|A_K\|_{L^2\to L^2}\) on this class, \(T=N/(4M)\), and a fixed taper \(w\) with the endpoint conditions through order two. Apply the finite \(N\)-term rule from the tapered proof. A direct bound for its error is
\[
 \|Z\|\|v_D\|\frac{\|w''\|_1}{T}+
 \|Z\| M^2\|v_D\|\|w\|_\infty\,\frac{T}{N+1}(e/4)^N.
\]
The first term holds for the exact integral for every buried \(K\) even with trapping. It follows by one integration by parts with \(h_K=A_Kv_D\), a second one with \(C_K=ZA_K\), and contractivity. The Taylor remainder uses the star-shaped estimate. Thus \(N\) can be chosen for the whole class at once, with no electrical size threshold. The coefficients still come from the posited inner and outer model. For fixed \(D\) and varying concentric inner balls crossing a shell resonance the exact tapered integral can have error of order \(1/T\). The special confocal receiver can use a different exact algebraic rule. [Concentric calculation](confocal-two-born-coefficients-and-stability.md)

## Uniformly separating a positive first Born response from a zero endpoint

The first distorted Born positive scalar equals \(\|h_K\|_2^2\). It is an exactly computable combination of the model's first coefficient, forward amplitude and background column. Fix a threshold \(\|h_K\|_2\ge s>0\). Then there exist a finite order \(J\) in **any complete orthonormal angular receiver basis**, including the prolate angular basis, and a positive lower bound on \(\|P_J(F_D-F_K)\|_2\) valid for every buried star-shaped \(K\) above that threshold. This includes arbitrary shell resonances. Here \(P_J\) retains the first \(J\) receiver coefficients of the one incident column.

A spectral way to find such a certificate on the fixed outer wall is to use \(B=(I-\Delta_\Gamma)^{1/2}\) and let \(a_J(\epsilon)\) be the lowest eigenvalue of
\(Z^*P_J Z+\epsilon B\), for \(\epsilon>0\), using the \(H^{1/2}\) form norm of \(B\). Then
\[
 \|P_J(F_D-F_K)\|_2^2\ \ge\
       a_J(\epsilon)s^2-\epsilon H^2.
\]
For the untruncated map, \(a_\infty(\epsilon)/\epsilon\to\infty\) as \(\epsilon\downarrow0\). Otherwise unit minimizers along a sequence would have bounded \(H^{1/2}\) norm and \(\|Zg\|_2\to0\). Compactness in \(L^2\) gives a unit limiting vector in the kernel of the injective exterior Dirichlet-to-far map. At fixed \(\epsilon\), \(a_J(\epsilon)\to a_\infty(\epsilon)\) because \(Z\) is compact and \(P_J\to I\) strongly. Choose small \(\epsilon\), then finite \(J\), to make the displayed bound strictly positive. The same argument applies to any candidate class giving the stated uniform trace bound. To implement numerical stopping, use a certified lower eigenvalue bound in the display.

**What worked.** The shape-independent preimage and variational estimate convert the positive distorted Born test into a uniform finite-receiver statement over an infinite-dimensional class, including shapes with arbitrarily small separation from the reporting wall. **What failed.** The constant depends on the imposed trace threshold. Approaching the true wall makes every column difference small. Unrestricted trapping at high frequency can also destroy the required common \(L^2\) layer bound; this rules out inferring the same rate from the displayed Taylor estimate for that class.
