# Two remote source rays recover the angular jets at a matched plane

Fix two distinct planar sound-soft obstacles, one real wavenumber \(k>0\), and one matched full plane-wave column at incidence \(d\). Choose the unit transverse vector \(t\) and put \(d(\alpha)=d\cos\alpha+t\sin\alpha\). For every pair of distinct real offsets \(b_0,b_1\), the point-source far-field differences on the two rays \(y=-Rd+b_i t\) determine **all incident-angle derivatives of the relative far-field column at \(d\)**. Arbitrarily sparse unbounded sequences of ranges on the two rays suffice. This is a statement about complex point-source comparisons, which can be calculated for two proposed walls. The original plane measurement itself specifies a receiver channel that is exactly blind for every one of these sources.

At discrepancy multiplicity two or three, the first correction vectors on the two rays are complex-linearly independent. More generally, an array of \(2m\) monopoles on those rays has two singular values of order \(R^{-3/2}\), two of order \(R^{-5/2}\), and so on through two of order \(R^{-m-1/2}\). The observations may be restricted to any fixed open receiver aperture. The earlier single-ray result gives a nonzero first curvature correction at these multiplicities. Two **prespecified** offsets give the whole sequence of independent responses and an exact test for which receiver functionals are blind. [Single-ray curvature and coherent sources](38-probes.md) · [Plane-angle jets and receiver null vectors](320-agreement-jet.md)

## The two offset coefficients

Let \(K(\alpha)\) be the difference of the two physical plane far patterns for incidence \(d(\alpha)\), a smooth function of receiver angle. Thus \(K(0)=0\). Write \(T_y\) for the difference of the total outgoing Green far patterns for a unit point source at \(y\). The direct free far patterns cancel. Mixed reciprocity gives \(T_y(\omega)=c_k[U_1(y,-\omega)-U_2(y,-\omega)]\) for a known nonzero constant \(c_k\). As a function of \(y\) the bracket is outgoing. Plane-wave reciprocity gives its far pattern at source-coordinate direction \(-d(\alpha)\) as \(K(\alpha)(\omega)\). Translation of the expansion center to \(b t\) multiplies that pattern by \(e^{-ikb\sin\alpha}\).

Consequently, for every finite \(L\),
\[
 c_k^{-1}\sqrt R\,e^{-ikR}T_{-Rd+bt}
   =\sum_{j=0}^L R^{-j}H_j(b)+O(R^{-L-1}),
\]
where the remainder holds after any fixed finite number of receiver-angle derivatives, and
\[
 H_j(b)=\frac{1}{(2ik)^j j!}
 \left[\prod_{s=0}^{j-1}\big(\partial_\alpha^2+(s+\tfrac12)^2\big)
       \big(e^{-ikb\sin\alpha}K(\alpha)\big)\right]_{\alpha=0}.              \tag{1}
\]
Indeed the planar exterior Helmholtz equation for \(u=e^{ikR}R^{-1/2}v\) reads
\(v_{RR}+2ikv_R+R^{-2}(\partial_\alpha^2+1/4)v=0\), giving the displayed recurrence. The differentiated finite-order expansion follows from Green representation on a fixed enclosing circle and the finite Hankel asymptotics, uniformly in its compact integration variable. The Cauchy data there depend analytically on the plane direction, so the same argument applies to their receiver derivatives. This exterior argument also applies to variational regular closed obstacles with connected exteriors. [Planar outgoing expansion](70-wall-turn.md) · [Hankel asymptotics and derivative bounds](https://dlmf.nist.gov/10.17) · [Mixed reciprocity](05-reciprocity.md)

Set \(K_s=\partial_\alpha^sK(0)\). At each \(j\ge1\), the two highest derivatives in \((2ik)^j j! H_j(b)\) are
\[
                         K_{2j}-2j ik b\, K_{2j-1}.                         \tag{2}
\]
All other terms use derivatives through \(2j-2\). The difference at the two offsets determines \(K_{2j-1}\); either offset then determines \(K_{2j}\). In particular
\[
 H_1(b)=\frac{K_2}{2ik}-bK_1.
\]
Each coefficient on a ray is a successive limit after subtracting the previous terms, so no spacing assumption on the unbounded range sequences enters. These limits concern exact data and do not supply a noise bound for infinite-order recovery.

## Rank and the physical source strengths

Use the unitary plane-wave scattering normalization, which multiplies \(K\) by a fixed nonzero scalar, and write \(A=S_1-S_2\). If \(h\) is the Dirichlet multiplicity on any one connected discrepancy chamber, the distributional null space \(V=\ker A\) has dimension at most \(h\) by chamber restriction. If \(W\) is its subspace of distributions supported at \(d\), then \(JS_1W\subset V\), with \(Jg(\omega)=\overline{g(-\omega)}\). Each nonzero member of \(JS_1W\) has a nonzero singular part at \(-d\), because \(S_1-I\) is smoothing. Thus \(W\cap JS_1W=0\) and \(\dim W\le\lfloor h/2\rfloor\). The angular delta and its first \(2m\) derivatives are linearly independent before applying \(A\). Equations (1)–(2) therefore give
\[
 \dim_{\mathbb C}\operatorname{span}\{H_j(b_i):1\le j\le m,\ i=0,1\}
   \ \ge\ 2m+1-\lfloor h/2\rfloor .                                       \tag{3}
\]
Here \(K_0=0\) accounts for the already matched plane. For \(h=2,3\) the dimension is exactly \(2m\). Receiver analyticity preserves this rank on every nonempty open aperture. [Distributional chamber injection and time reversal](320-agreement-jet.md)

For each of the two offsets use the \(m\) source ranges \(s_lR\), with fixed distinct \(s_l>0\). Normalize each column on the left of (1). At either offset take the fixed column combinations given by the inverse of the Vandermonde matrix \((s_l^{-j})_{l,j=1}^m\). The resulting columns are \(R^{-j}[H_j(b_i)+O(R^{j-m-1})]\). At a doublet or triplet the bracketed columns converge to independent vectors. Their map from \(\mathbb C^{2m}\) is bounded above and bounded below uniformly at all sufficiently large \(R\). The min–max inequalities for singular values now give the two copies of each order \(R^{-j}\). Undoing the bounded invertible Vandermonde transformation preserves these orders. Undoing the source normalization contributes \(R^{-1/2}\), up to diagonal unit phases and fixed positive range factors. The same result holds for \(2m\) suitable *fixed point receivers* in any open aperture. Indeed evaluations on that aperture separate the limiting \(2m\)-dimensional analytic function space, hence some \(2m\) of them give an isomorphism. The constants and the selected receivers may depend on the pair.

## What the measured receiver can see

Let \(L\) be any continuous complex-linear receiver functional on smooth patterns. Annihilating all the \(T_y\) on both unbounded range sequences is equivalent to annihilating all plane-column differences. In one direction, (1)–(2) give \(L K_s=0\) for every \(s\), and analyticity in \(\alpha\) gives \(LK(\alpha)=0\) everywhere. Conversely the scalar outgoing field \(L T_y\) in the source variable has zero far pattern and vanishes in the unbounded common exterior by Rellich. It follows that the closed linear span in \(C^\infty\) of the point-source differences on **those two sparse rays** equals the closed span of all incident plane differences. In particular, when \(\dim V=2\), its full distributional annihilator in the unitary normalization is spanned by \(\delta_{-d}\) and \(\delta_d+p\), where \(p=(S_1-I)\delta_d=(S_2-I)\delta_d\) is fixed by the measured plane. Pairings with these vectors use the convention of 320. Both constraints apply to every exterior pole. [Measured adjoint kernel](320-agreement-jet.md)

For one candidate these two channels obey an explicit calibrated identity. Write \(g_D(\omega,y)=G_D^\infty(\omega,y)\) for the *total* point-source far coefficient. In the incoming plane-wave normalization, conjugation of the measured total gives the total with incidence \(JS_D\delta_d=\delta_{-d}+Jp\). Mixed reciprocity in both terms then gives
\[
 g_D(d,y)+\int_{S^1}\overline{p(\omega)}\,g_D(\omega,y)\,d\sigma(\omega)
       =\frac{c_k}{\overline{c_k}}\,\overline{g_D(-d,y)}.                 \tag{4}
\]
Indeed change the plane incidence variable \(e=-\omega\) in the Herglotz integral for \(Jp\). Its weight becomes \(\overline{p(\omega)}\). The common right side equals \(c_k\overline{U_D(y,d)}\). Thus the datum fixes an angular integral combined with the forward receiver, including its phase, for **every** exterior pole in the accessible region. Relation (4) explains the two annihilators above at the level of individual measured values. [Conjugation of physical scattering solutions](../../Schiffer_Ansh/scratchpad/reversed-column.md)

The first useful receiver derivative at the reciprocal bearing has an exact characterization. Let \(s\) be the first index with \(K_s\ne0\). For \(0\le u<s\), reciprocity in the reciprocal angular coordinates gives \(\partial_\omega^u K(\alpha)(-d)=0\) for every incidence \(\alpha\), and Rellich gives \(\partial_\omega^u T_y(-d)=0\) for every exterior pole. Conversely \(f(\alpha)=\partial_\omega^s K(\alpha)(-d)\) is not identically zero, since reciprocity would otherwise give \(K_s=0\). The \(s\) independent jets through order \(s-1\) belong to \(W\), so \(1\le s\le\lfloor h/2\rfloor\). At a doublet or triplet **one additional receiver-angle derivative** suffices. Let \(q\) be the finite vanishing order of \(f\) at zero. We have \(q\ge s\), since the full incoming derivatives of order below \(s\) vanish. Put \(j=\lceil q/2\rceil\). Formula (1) shows that all lower coefficients vanish for every offset. If \(q=2j\), its first surviving coefficient is a nonzero multiple of \(f^{(2j)}(0)\) for every offset. If \(q=2j-1\), it is the same nonzero multiple of
\[
                     f^{(2j)}(0)-2j ikb\,f^{(2j-1)}(0).
\]
At most one real offset kills this leading term. For every offset retaining this coefficient, in particular for at least one of any two prescribed offsets, \(|\partial_\omega^s T_{-Rd+bt}(-d)|\asymp R^{-1/2-j}\) for every sufficiently large \(R\). The argument gives finite \(j\) for the pair; (3) controls the full vector ranks and gives no bound here for this prescribed scalar receiver. The original measured value is \(T_y(-d)=0\) **to all orders on every ray**. Its source-position derivatives vanish as well. The first distinguishing derivative is in the receiver angle; its order is the incident-column contact order \(s\). Thus these comparisons give a finite-channel distinction for a proposed last pair while leaving uniqueness from its original column open.
