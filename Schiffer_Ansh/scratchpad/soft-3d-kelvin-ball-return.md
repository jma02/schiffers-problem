# Strictly convex nonsymmetric analytic sphere-type obstacles from a physical Kelvin return

Fix any positive wave number \(k_0\). There are real-analytic, strictly convex, nonrotational solids arbitrarily close to the unit ball in any prescribed finite smooth norm whose individual plane-wave columns distinguish them from **every** admissible sound-soft rival at \(k_0\), for **every incident direction**. A single constructed solid also works throughout a neighborhood of \(k_0\), or throughout small neighborhoods of any preassigned finite set of positive frequencies. For any prescribed large compact positive frequency band the construction works throughout the band on every compact set of directions avoiding the two axial directions of its mark. This is an actual spherical-topology return, with a curved native Dirichlet wall. Its estimates below are specific to the inverted ball and its latitude automorphisms.

## 1. The native spherical collar and the localized angular scale

Choose an interior Kelvin center \(c=t e_3\), \(|t|<1\), of the original unit ball. The map \(Y=(1-t^2)(x-c)/|x-c|^2-c\) sends its exterior to the punctured unit ball, its wall to \(|Y|=1\), and spatial infinity to \(-c\). Write \(Y=(w,z)\in\mathbb C\times\mathbb R\). Set \(F_m(w,z)=(f_m(w),z)\), \(f_m(w)=w-\epsilon w^m\), \(\epsilon=m^{-P}\), with \(P\) sufficiently large for the requested finite number of derivatives. The true marked surface is the inverse Kelvin image of \(F_m(S^2)\); use its bounded filled side. Since \(\sup_{|w|\le1}|f'_m-1|\le m\epsilon\), the map is one-to-one on the closed cylinder \(|w|\le1\) by the Lipschitz inequality on the convex meridian disk. The compact marked surface stays separated from the inverse pole \(-c\), and is \(C^r\)-close to the sphere for every fixed \(r<P\), in particular strictly convex. The images of a fixed thin native spherical shell inside \(|Y|=1\) parametrise its actual exterior collar.

Kelvin conjugation takes the physical equation locally to \(\Delta v+Q(Y;k)v=0\), where \(Q\) is the positive real-analytic inverse-square conformal-length factor squared times \(k^2\), explicitly \(Q=k^2(1-t^2)^2/|Y+c|^4\). The multiplier is smooth and nonzero near the wall. The further pullback by \(F_m\) satisfies exactly \(\Delta_w W+|f'_m|^2(\partial_z^2+Q(F_m(w,z);k))W=0\), including at \(f'_m=0\), by the chain rule. Localize about the native equator using
\[
 w=e^{-s+i\theta}\sqrt{1-z^2},\qquad z=Z/\sqrt m,\qquad g(z)=\tfrac12\log(1-z^2).
\]
The native boundary is \(s=0\), the exterior is \(s>0\). At fixed physical \(w\) the height derivative becomes \(\sqrt m\,\partial_Z+g'(z)\partial_s\). With \(A=|wf'_m(w)|^2\) the equation in the selected collar is
\[
 (1+Ag'^2)W_{ss}+W_{\theta\theta}+2\sqrt m\,Ag' W_{sZ}
       +m A W_{ZZ}+A g'' W_s+A Q W=0.                                             \tag{1}
\]
Complexifications of absolute squares in all estimates mean the product with the reflected factor. Thus neither derivatives of the large polynomial coefficient nor division by \(f'_m\) is needed to formulate (1).

Set \(T=((P-1)\log m+\log\log m+\log A_0)/m\) for any fixed \(A_0>2P\), \(T'=T+1/m\), \(L=2T'\), \(H=1+\log m\), and \(K=\sqrt m H\). In particular \(TK\to0\). Expand periodically in \(\theta\), with Fourier index \(n\), and in powers of the *local complex height* \(Z\), with Taylor index \(j\ge0\). Use the norm \(\sum_{n,j}e^{w|n|}r^j|a_{nj}|\) for a fixed height radius \(r\). Also use the stronger strip norm that places the real \(s\)-supremum **inside** each coefficient sum, including its weight. In the exterior use \(w(s)=T'-s/2\); inward at \(s=-u\) use \(w_0(u)=T'-u\). All fixed height radii below, say up to 8, are available for sufficiently large \(m\). On these strips \(\|A\|\le C H^2\). Indeed \((1-Z^2/m)^{(m-1)/2}\) is uniformly bounded on each such disk and the marked derivative has weighted size \(m\epsilon e^{mT'}=O(H)\). The conjugated free potential \(Q\) stays uniformly bounded in this Fourier–Taylor algebra: the unmarked squared inverse denominator is nonzero on a fixed smaller complex neighborhood of the free equator, and the marked positional changes have weighted size \(O(H/m)\). These bounds also hold with the coefficientwise supremum in \(s\): the polynomial factors have finitely many angular frequencies, and analytic composition about the base uses an absolutely convergent series on a fixed larger complex neighborhood. Height Taylor tails are bounded by contour shift to a larger fixed disk.

After dividing (1) by \(1+Ag'^2\), the meridian Laplacian has an additional forcing term \(D W_{\theta\theta}\) with \(D=Ag'^2/(1+Ag'^2)\). The bounds on the fixed \(Z\)-disk are
\[
 \|D\|\le C H^2/m,\qquad \|D_\theta\|\le C H^2,
\]
since \(g'(Z/\sqrt m)=O(m^{-1/2})\), and the angular derivative of \(A\) costs at most \(Cm\) on its finitely many frequencies. The denominator is inverted by a small geometric series. The coefficients of \(W_{sZ}, W_s\) cost at most \(C H^2\le CK\); that of \(W_{ZZ}\) costs at most \(C K^2\), and that of \(W\) costs \(C H^2\). Each coefficient bound has an extra exponentially decreasing factor in its height Taylor index when used at a smaller fixed radius. Only the small \(D\) multiplies a second meridian derivative.

## 2. Physical analyticity in the scaled height

For real \(|b|<1\) the maps
\[
   G_b(w,z)=\left(\frac{w\sqrt{1-b^2}}{1+bz},\ \frac{z+b}{1+bz}\right)
\]
preserve the unit sphere and the unit ball, since \(1-z'^2=(1-z^2)(1-b^2)/(1+bz)^2\) and the same positive factor multiplies \(|w|^2\). On the equator \((e^{-s+i\theta},0)\) they take exactly the local form of §1 with \(z=b\). For complex \(|b|\le 10/\sqrt m\) and real \(|(w,z)|\le1\) one has
\[
 |w'|\le\sqrt{1-z^2}\,\frac{\sqrt{1+|b|^2}}{1-|b||z|}
    \le \sqrt{(1+|b|^2)/(1-|b|^2)}\ \le 1+C|b|^2.
\]
The middle bound follows by maximizing over \(|z|\), with maximizer \(|z|=|b|\). Consequently \(|(w')^m|\le C\), and equally for the reflected \(\bar w\) factor. All prescribed fixed derivatives of the composed marked maps stay uniformly bounded by choosing \(P\) sufficiently large. Their first derivatives are uniformly close to the identity ones as \(m\to\infty\). This quadratic dependence on complex height, instead of a linear one, supplies the critical \(m^{-1/2}\) longitudinal width.

Apply the physical pulled-back divergence-form Dirichlet problem on a fixed thin real shell \(r_0<|Y|<1\), using the analytic maps \(F_m\circ G_b\) and the above conformal scalar potential. Choose \(r_0>|t|\) close enough to one to avoid the Kelvin singularity and absorb the uniformly bounded zeroth term by radial Poincaré for the homogeneous two-sided Dirichlet problem. For the stated complex parameters the real part of the principal form stays uniformly coercive by small complex perturbation from the unit metric. The Dirichlet data on the inner sampling sphere \(|Y|=r_0\) are the physical field evaluated at a common positive clearance; they extend uniformly and holomorphically to these parameters. This follows by the harmonic lift \(e^{k x_4}U\) in fixed free real balls and the compact-band uniform ordinary exterior bound. Dirichlet inversion is thus holomorphic in \(b\). Equality for real \(b\) and uniqueness identify it with the actual continuation. Sobolev elliptic boundary regularity gives uniform bounds for any fixed required finite derivatives on the smaller shell up to its zero wall, uniformly in \(b\). At the equatorial sample this gives, for any fixed real \(s_0>0\) sufficiently small and \(0<s<s_0\),
\[
 \sup_s\Big((1+|n|)\,|W_{nj}(s)|/s+| (W_s)_{nj}(s)|\Big)
               \le C(1+|n|)^{-3}8^{-j}.                                         \tag{2}
\]
Use Cauchy's integral on \(|b|=8/\sqrt m\) for the \(Z\)-Taylor coefficients, and four more real tangential derivatives for the summable meridian tail. The factor \(s\) follows from the zero bottom data. The undeformed real limit is uniform in \(k,d\) on compact sets by fixed-domain scattering continuity.

## 3. Green estimate with Fourier and Taylor indices

Let \(B=W(L)/L,\ q=W_s(0)\). For the meridian Dirichlet Green kernel of \(-\partial_{ss}+n^2\), use the same shifted bounds as in [the torus calculation, §2](soft-arbitrary-analytic-torus-self-return.md). Split each height index \(j\) at \(N_j=\lceil b_* K(1+j)\rceil\) with sufficiently large fixed \(b_*\). Use the component norm \(X_j\) summing over Fourier \(n\) the real-strip supremum of \(e^{w(s)|n|}\) times
\[
        (N_j+|n|)|W_{nj}(s)|+|(W_s)_{nj}(s)| .
\]
For low \(|n|\le N_j\), (2) directly bounds this contribution by \(C(1+L N_j)e^{T'N_j}8^{-j}\), summable with radius-two height weight since \(T'K\to0\). The homogeneous top-data contribution is bounded likewise without the positive exponential; one top angular derivative pays the factor \(1+L|n|\) for the normal derivative. For a high mode, the time-integrated weighted Green kernel gains \(C/|n|^2\) for the value, \(C/|n|\) for the two first derivatives. By taking each coefficient supremum before summation, these bounds can be used at their actual \(n\). In particular a forcing \(\partial_\theta(DW_\theta)\) costs at most \(C\|D\|\sum_j2^jX_j\) in the aggregated high-mode norm, which is absorbable. Rewrite \(DW_{\theta\theta}\) this way minus \(D_\theta W_\theta\); the latter term has a first-derivative coefficient costing at most \(CK\).

For a coefficient of height degree \(p\) multiplying \(\partial_Z^h W_l\), the output degree is \(j=l-h+p\), so \(l\le j+2\); derivative factors are bounded by \((1+l)^h\), with \(h=0,1,2\). The remaining high-mode estimate is therefore bounded by summing the exponential coefficient tails times
\[
   \frac C{N_j}\left[K(1+l)+\frac{K^2(1+l)^2}{N_l}\right]X_l,
\]
where the indices satisfy the displayed convolution relation. Summing with radius-two weights costs at most a fixed constant because the coefficients have a larger height disk. The choice of large \(b_*\) absorbs this term. Cap the meridian exponent at a finite ceiling first, so (2) ensures finiteness; the weighted difference and convolution inequalities survive the capping. Consequently \(\sum_j2^j X_j\le C\).

In the wall derivative Green formula, the high derivative forcing \(\partial_\theta(DW_\theta)\) gains a uniform constant even with the angular factor \(|n|\): the weight-shifted boundary derivative kernel is bounded by \(C e^{-|n|v/2}\) and \(\int_0^L |n|e^{-|n|v/2}dv\le2\). This is another reason to keep the separate coefficient suprema. The other forcing terms cost \(CLK\) after lowering the height radius to pay the powers of \(l\). Hence for some \(1<r<2\),
\[
 \left\|q-\left(\frac{|n|L}{\sinh(|n|L)}B_{nj}\right)_{nj}\right\|_{T',r}
        \le C(LK+H^2/m)\longrightarrow0.                                        \tag{3}
\]
The zero multiplier limit is one. The real equatorial top values converge in \(C^2(\theta)\) to the true undeformed conormal in these coordinates. The uniform real tails from (2), bounded exponential-times-hyperbolic multiplier, and (3) give convergence of the continued free equatorial Cauchy term at every \(0\le u\le T\), uniformly in the real longitude. The sign is reversed on changing from \(s\) to \(u=-s\).

## 4. Follow the actual three-dimensional field to its second contact

Inward use the state \((Y_u,Y_\theta,K Y_Z,KY)\) for \(Y(u)=W(-u)\), with zero initial value for the original field and initial first state entry \(-q\). Free meridian propagation costs precisely \(e^{|n|(u-v)}\) between \(v\) and \(u\). The mixed and longitudinal forces cost at most \(C K\) times the state and one height derivative on a smaller Taylor disk. The remaining \(D\partial_\theta Y_\theta\) costs one extra meridian derivative times \(CH^2/m\). Reserve \(1/(2m)\) of the initial meridian strip above the horizon \(T\), and a fixed positive fraction of the initial height radius. For a \(p\)-fold Volterra iterate distribute each reserve equally among the \(p\) steps. Its norm is bounded by
\[
       C\,[Cp(K+H^2)]^p\frac{T^p}{p!}\le C(C'KT)^p.
\]
The meridian accuracy is possible precisely because \(m\|D\|=O(H^2)\). This constructs the analytic Cauchy solution throughout the inward strip, with state error \(O(KT)\). Identification with the physical pullback and Cauchy uniqueness on intermediate slices use the remaining positive angular and height analyticity; the normal coefficient \(1+Ag'^2\) has already been uniformly inverted in this neighborhood. At height zero this proves
\[
        \sup_{0<u\le T,\theta,k,d}\left|Y(u,\theta,0)/(-u)-q_0(\theta;k,d)\right|\to0,
\]
where \(q_0\) is the native base-sphere trace derivative, including the smooth nonzero Kelvin factor.

For every wave with a common positive lower bound on \(\max_\theta |q_0|\), choose near that maximum a longitude satisfying \((m-1)\theta\in2\pi\mathbb Z\). Along it the physical path in the equator is \(f_m(e^{u+i\theta})=e^{i\theta}(e^u-\epsilon e^{mu})\), starting at \(e^{i\theta}(1-\epsilon)\). It immediately moves into the marked true solid and returns to the identical initial point before \(T\), since \(e^T-\epsilon e^{mT}<1-\epsilon\). The continuation stays nonzero at every positive \(u\) along the selected path. A strictly buried rival would supply a genuine physical solution analytic near the start and thereafter until first contact with the rival. Its pullback solves (1) even when \(f'_m=0\); it cannot hit a rival zero wall while nonzero, and the return to its initial zero wall is contradictory. The earlier [same-sided contact](contact-audit.md) handles a contained rival touching a true wall.

## 5. Select the latitude and verify symmetry breaking

The inverted equator corresponds on the original unit sphere to \(x_3=\mu_0=2t/(1+t^2)\). For the native sphere write the physical conormal \(Q_k(d\cdot x)\). This is real analytic for \(-1\le d\cdot x\le1\) (the spherical series also extends across the endpoints) and nonzero as a function; otherwise its whole physical wall has zero Cauchy data. Its real zeros on this compact interval are finite. Choose \(\mu_0\in(-1,1)\) avoiding their union with their negatives at the finite set of prescribed frequencies. Each \(Q_k(\pm\mu_0)\) stays nonzero throughout a neighborhood of these frequencies by continuity. For the two axial \(d\)'s these are the measured conormal values on the chosen circle. For every other \(d\), \(d\cdot x\) runs through a real interval of positive length along the circle, so its conormal is nonzero somewhere there. Compactness gives the required uniform lower bound after taking a sufficiently small closed frequency neighborhood. On a large compact band and a compact sector of directions with transverse projection uniformly nonzero, the same argument works at once without the two special latitude checks. The [exterior nonzero set of the ball](soft-rotational-squeezed-neighborhood.md) is connected at every wave, choosing any rotation axis nonaxial at that wave. Compact-band [exterior openness](soft-compact-band-exterior-access.md) thus puts every admissible equal-data soft rival inside this sufficiently small marked shape, completing the full uniqueness assertion.

The body is invariant under rotation by \(2\pi/(m-1)\) about the vertical axis, since the Kelvin maps and the meridian mark commute with that rotation. It is not invariant under all rotations about this axis: already its preimage in the equatorial plane of the inverted ball has boundary of varying radius \(|1-\epsilon e^{i(m-1)\theta}|\). The Kelvin change commutes with all these rotations. A compact body with two distinct continuous rotational axes through its centroid would be a ball, because their infinitesimal rotations and bracket generate all rotations. Hence a nonball with a continuous rotation group has a unique invariant rotation axis. The finite rotation above, of angle different from 0 and \(\pi\), could preserve such an unoriented axis only if it were vertical. The contradiction establishes actual absence of continuous rotational symmetry.

**What worked.** Gaussian decay of \((1-z^2)^{m/2}\) in real height has a complex counterpart: a global spherical latitude shift of height \(c/\sqrt m\) increases the complex meridian radius by only \(O(1/m)\). Fourier in longitude and Taylor in that scaled latitude make both the curved native Dirichlet wall and the extra physical derivative controllable through the return. Moving the Kelvin center calibrates all incident directions at a prescribed frequency.

**Where it stops.** The fixed-shell latitude automorphism uses the spherical inverted wall. For a general wall the same holomorphic shift need not respect its zero boundary. The full-band all-direction conclusion requires either the stated latitude test or an additional treatment of axial waves whose conormal vanishes identically on that latitude. The argument constructs nonsymmetric strictly convex spheres near the ball and does not claim high-smooth-norm density among all sphere-shaped surfaces.
