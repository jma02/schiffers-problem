# One wave identifies nonelliptical planar hard obstacles at low frequency

For each integer \(p=2\) or \(p\ge4\), and each fixed \(0<b<1/p\), let \(D\) be the bounded Jordan obstacle with boundary
\[
z=f(e^{i\theta}),\qquad f(t)=t+b t^{-p}.
\]
There exists \(k_0(D)>0\) such that, for every \(0<k<k_0(D)\) and every prescribed incident direction, the sound-hard far field identifies \(D\) among **all** admissible bounded planar \(C^2\) obstacles with connected exterior. The rival can be disconnected. For \(p=3\) the proof covers \(0<b<4/27\). Translation, rotation and dilation transfer the result to the transformed obstacles with the wavenumber scaled accordingly. The method also gives a relatively open family of nonsymmetric examples in finite Laurent coefficient spaces.

These claims concern fixed shapes and give qualitative frequency thresholds. The univalent exterior parametrization follows from \(|t^{-p}-u^{-p}|\le p|t-u|\) for \(|t|,|u|\ge1\). The boundaries have rotational symmetry of order \(p+1\ge3\) and are noncircular, so they are not ellipses.

## Experiment 1. A singular conformal ray as a test against every rival

Write \(t=e^{s+i\theta}\), and use the exterior conformal coordinates for a finite Laurent map \(f(t)=t+\sum_{j=1}^p b_j t^{-j}\) regular and univalent on \(|t|\ge1\). A complex constant can be removed by translating the shape. Let \(U\) be its physical field pulled back to the half-cylinder \(s\ge0\). Its regular continuation to finite strips of the whole cylinder solves
\[
U_{ss}+U_{\theta\theta}+k^2|t f'(t)|^2U=0,\qquad U_s(0,\theta)=0.
\]
The continuation does not require the physical inverse map to be one-to-one on the inner strip. See the [finite Fourier coupling proof](algebraic.md).

Identify the incident direction with \(e^{i\alpha}\), put \(L=\Re(e^{-i\alpha}f(t))\), and solve the two static Neumann problems by
\[
X=(e^s+e^{-s})\cos(\theta-\alpha),\qquad
Y=-L^2/2+H.
\]
Here \(H\) is harmonic with \(H_s(0,\theta)=g(\theta)=LL_s(0,\theta)\), and grows at most linearly in \(s\) towards \(+\infty\). Explicitly, if
\[
g(\theta)=g_0+\sum_{m\ge1}(g_m\cos m\theta+\tilde g_m\sin m\theta),
\quad
H=g_0s-\sum_{m\ge1}\frac{e^{-ms}}m (g_m\cos m\theta+\tilde g_m\sin m\theta).
\]
All sums are finite. The normalization of \(X\) follows from \(X_s(0)=0\) and decay of \(X-L\) at the exterior end. The real \(X,Y\) satisfy \(\Delta_{\rm cyl}X=0,\ \Delta_{\rm cyl}Y=-|tf'|^2\) and both have zero radial derivative at \(s=0\).

For every fixed \(T>0\), uniformly in \(\alpha\), the continuation has the expansion
\[
U=1+C(k,\alpha)+ikX+k^2Y+R,\qquad
\|R\|_{C^2([-T,0]\times S^1)}=o(k^2),\qquad C=O_D(k^2(1+|\log k|)).
\tag{1}
\]
Here is a derivation addressing the instability of Cauchy continuation. On the true physical boundary the fixed-shape Neumann single-layer expansion gives the displayed coefficients up to a spatial constant and a trace error \(O_D(k^3(1+|\log k|)^2)\). Indeed the continuous-density operator \(L_k=-I/2+K_k'\) is invertible for all small \(k\) with \(L_k-L_0=O_D(k^2(1+|\log k|))\), by invertibility of the static exterior Neumann layer equation. The density is \(ik L_0^{-1}(-\partial_\nu L)+k^2L_0^{-1}(L\partial_\nu L)+O_D(k^3(1+|\log k|))\). The first coefficient has zero total charge by its flux; the logarithmic constant of the kernel times the charge of the second coefficient is included in \(C\). Exterior harmonic uniqueness identifies the nonconstant parts with \(X,Y\) above. This layer argument applies to every fixed smooth boundary. [Operator bounds and layer expansion](hard-low-frequency-ovals.md)

The Fourier coefficients of the physical trace of \(U\) decay faster than any fixed exponential, with constants uniform for small \(k\) and all \(\alpha\). To see the uniformity, on any fixed real strip \([0,L_0^*]\) the physical field is bounded uniformly, by the same single-layer estimate, and the finite Fourier coefficients of \(k^2|tf'|^2\) are uniformly bounded there. Even reflection, followed by the massive one-dimensional Green estimate with the decaying Fourier weight, uses only these bounds and the finite angular bandwidth. Taking \(L_0^*\) sufficiently large gives any desired exponential rate at \(s=0\). [Green-kernel estimate](algebraic.md)
The functions \(X,Y\) have finite Fourier support at the wall. Thus the trace coefficients of \(R\), by taking the geometric mean of the small sup-norm trace bound (weight \(9/10\)) and the fast decay (weight \(1/10\)), satisfy \(o(k^2)e^{-B|n|}\) for every fixed \(B\), uniformly. The trace \(R_s(0)=0\). Its interior forcing is \(-k^2|tf'|^2(C+ikX+k^2Y)\), which is a finite Fourier sum of size \(O_D(k^3+k^4|\log k|)\) on each fixed inner strip. In the coefficient norm weighted by \(e^{(B+T-\tau)|n|}\) for \(\tau=-s\in[0,T]\), the free mode propagation costs \(e^{|n|(\tau-\sigma)}\), absorbed by the decreasing weight. The finitely many mode shifts from the potential cost a fixed constant depending on \(T,B,f\), uniformly in small \(k\). The Duhamel bound on \((R_n,R_n'/(1+|n|))\) therefore propagates \(o(k^2)\) in the weighted sum throughout the strip. Recovering the second radial derivatives from the equation proves (1).

Consider an inward parameter ray at angle \(\beta\), from \(r=e^s=1\) to a critical point \(r_c e^{i\beta}\) of \(f\), \(0<r_c<1\). Require that \(f'\ne0\) on its open intermediate segment, some first derivative of \(X\) at the endpoint is nonzero, and
\[
|Y_sX_\theta-Y_\theta X_s|\ \ge m|\log r|\qquad(r_c\le r\le1)
\tag{2}
\]
for a positive margin \(m\). The physical rival lies inside \(D\), since the fixed-shape global small-\(k\) layer bound gives \(|u^s|<1\) on the exterior, and its single-valued phase current excludes any protrusion. [Inclusion proof](hard-low-frequency-ovals.md)

The determinant of the two real gradients of the continued field in cylinder coordinates is \(k^3(Y_sX_\theta-Y_\theta X_s)+o(k^3)|s|\). For the error's factor \(|s|\), use \(R_s(0)=X_s(0)=Y_s(0)=0\) and the \(C^2\) estimate in (1). Suppose a strictly smaller rival has no contact with the true wall. Begin along the physical ray at \(s=0\) after following it in from the exterior, and continue until the first rival boundary or the critical endpoint. At each intermediate regular point with no previous contact, the continued germ equals the physical rival field by unique continuation along that one path. This holds whether or not the inner complex coordinate has a global inverse. A first contact at \(r>r_c\) would force both real gradients tangent there, which contradicts (2) and invertibility of the conformal differential.

If there is no earlier contact, \(|\nabla\Im u|\) along the physical path diverges towards the critical value: the physical gradient norm is \(|\nabla_{\rm cyl}\Im U|/|tf'(t)|\), its numerator stays bounded below by a fixed positive multiple of \(k\), and its denominator tends to zero. The physical field of the rival has bounded gradient locally up to its closed \(C^2\) exterior, including at a possible first contact at that endpoint. This gives the contradiction. A rival must thus touch the true Jordan boundary. The planar same-sided contact theorem propagates equality around this boundary, and connectedness of the rival exterior then gives equality of the full obstacles. [Planar contact theorem](hard.md)

**What worked.** A singularity reached through one specific path suffices. Conditions (1) and (2) check that the rival can neither hide that singularity behind an earlier wall nor remain regular at the path endpoint.

**Where it stops.** A branch point alone permits a rival boundary to block continuation somewhere before the critical point. The derivative condition along the incoming path supplies additional information.

## Experiment 2. Compute the determinant for a nonconic family

For \(f=t+b t^{-p}\) with \(0<b<1/p\), its \(p+1\) critical rays have angles \(2\pi j/(p+1)\), with \(r_c=(pb)^{1/(p+1)}\). Rotating by one of these angles preserves the shape. Work on the positive real parameter axis, taking \(\alpha\) relative to that selected ray, \(A=\cos\alpha,B=\sin\alpha\). Before the critical endpoint \(f'\ne0\). There \(X_\theta=(r+r^{-1})B\).

To compute the determinant write
\[
g(\theta)=\tfrac12(1-pb^2)+\tfrac12\cos(2\theta-2\alpha)
-\tfrac12(p-1)b[\cos((p-1)\theta+2\alpha)+\cos((p+1)\theta)]
-\tfrac12p b^2\cos(2p\theta+2\alpha).
\]
This is \(L(0,\theta)L_s(0,\theta)\). Each nonconstant term contributes to \(H_s\) with the same cosine times \(r^{-m}\) and to \(H_\theta\) with sine and that same weight. At \(\theta=0\),
\[
\begin{split}
L&= A(r+br^{-p}), &L_s&=A(r-pbr^{-p}), &L_\theta&=B(r-pbr^{-p}),\\
X_s&=A(r-r^{-1}), &X_\theta&= B(r+r^{-1}).
\end{split}
\]
Substitution and cancellation yield
\[
\frac{Y_sX_\theta-Y_\theta X_s}{B}
=-\frac{(r+r^{-1})(r^{-2}-1)}2
\left[1+(p-1)b r^{1-p}-p b^2\sum_{j=0}^{p-1}r^{-2j}
-\frac{4A^2r^2}{1+r^2}\right].
\tag{3}
\]
One way to check cancellation is to collect the \(A^2\) terms on the left after division by \(B\). They sum to \(2(r^{-1}-r)A^2\), independent of \(b\).

The first three bracket terms are strictly greater than \(1-1/p\) on \([r_c,1]\). Indeed \(b\le r^{p+1}/p\) implies
\[
p b^2\sum r^{-2j}\le b \sum r^{p+1-2j}
\le p b r^{3-p}.
\]
Thus those three terms are at least \(1+[(p-1)-p r^2]b r^{1-p}\ge1-b r^{1-p}>1-1/p\), as \(b r^{1-p}\le r^2/p\) and \(b<1/p\) at \(r=1\). For \(p=2\) or \(p\ge4\), there exists a critical ray with \(A^2\le 1/4\). When \(p+1\) is odd the unoriented lines through the critical rays have spacing \(\pi/(p+1)\), giving deviation at most \(\pi/(2(p+1))\) from the desired perpendicular. For \(p+1\) even and at least six the deviation is at most \(\pi/(p+1)\le\pi/6\). On this ray \(4A^2r^2/(1+r^2)\le1/2\) and \(|B|\ge\sqrt3/2\). Compactness of the closed radial interval and the strict inequality give the required margin. For \(p=2\) strictness matters at the endpoint of the coarse estimate. Since \(r^{-2}-1\ge2|\log r|\) for \(r\le1\), this proves (2) uniformly in incidence.

When \(p=3\) the nearest perpendicular critical line only ensures \(A^2\le1/2\). If \(0<b<4/27\) then the first three terms of the bracket are strictly greater than 1. Indeed, dividing \(p b^2\sum r^{-2j}\) by \(b r^{1-p}\) gives at most \(p^2 b r^{1-p}\le p(pb)^{2/(p+1)}<p-1\) under this condition. The last term is at most 1. The previous argument proves (2). This finishes the theorem.

**What worked.** The \(b\)-dependent part of the static determinant is independent of the illumination angle after the common sine factor is removed. Choosing among the actual critical points provides a uniformly transverse ray for a whole range of noncircular obstacles at every incidence direction.

**Where it stops.** For \(p=3\), \(b>2/9\), and incidence halfway between consecutive critical rays, the bracket at \(r=1\) equals \(2b-9b^2<0\). Thus a universal argument requiring the positive bracket bound on those four rays fails there. This does not exhibit an equal-data rival.

## Experiment 3. Break the rotational symmetry

Fix one shape in the proved range and a finite Laurent degree bound \(P\ge p\). Allow small complex perturbations of all coefficients of \(t^{-1},\ldots,t^{-P}\), including previously zero coefficients. All sufficiently small such perturbations of this fixed map satisfy the same one-wave uniqueness conclusion for some shape-dependent positive frequency threshold, uniformly in incidence. In particular nonsymmetric examples occur already when \(p=P=2\).

For details, original injectivity and regularity on the exterior persist because \(\sum_{j=1}^P j|b_j|<1\) is open and the exterior difference inequality proves injectivity there. The \(p+1\) original simple critical parameters persist individually, with radius \(r_j\) and angle \(\beta_j\) continuous in the coefficients. No other critical point lies farther along the short radial segment \([r_j,1]e^{i\beta_j}\): use the nonzero lower bound away from a small neighborhood of the original critical point and simplicity within that neighborhood. Extra critical points possibly approaching zero stay below all the segments. The formulas of Experiment 1 for \(X,Y\) and all their fixed derivatives depend continuously on the map coefficients, on every \([r_*,1]\) with \(0<r_*<\min r_j\). This holds for each fixed finite \(P\) since \(g\) is a finite Fourier polynomial. The determinant divided by \(\log r\) extends continuously at \(r=1\), by its identically zero boundary value and its radial derivative.

For each of the finitely many rays use the closed set of incidence angles for which that original ray was nearest to a perpendicular. On each closed set the strict positive modulus margin in (2), after division by \(|\log r|\), and the nonzero endpoint derivative of \(X\) persist by uniform continuity. This applies also over the small change in endpoint radius and the change of the ray angle, parametrizing the segments by normalized log length. Those angle sets cover the circle. Experiment 1 applies for the perturbed shape without assuming any exact symmetry of its measured data.

For a concrete choice of symmetry breaking, perturb a trifoil by a term \(c/t\) with small nonzero complex \(c\) whose argument is not an integer multiple of \(\pi/3\). A proper rotation of the image forces, by uniqueness of the normalized exterior conformal map and its zero constant coefficient, rotation about zero and the identity \(f(e^{i\gamma}t)=e^{i\gamma}f(t)\). The \(t^{-1}\) and \(t^{-2}\) coefficients force both \(e^{2i\gamma}=1\) and \(e^{3i\gamma}=1\). A reflection in a line would give \(f(e^{i\gamma}\bar t)=e^{i\gamma}\overline{f(t)}\) after centering. In that relation \(e^{3i\gamma}=1\) and \(c=e^{2i\gamma}\bar c\), which would require \(\arg c\) to be a multiple of \(\pi/3\). Thus the perturbed example has no nonidentity Euclidean symmetry.

**What worked.** Simple conformal critical points and strict determinant margins survive perturbations even when every rigid symmetry is lost. The rival class in this argument remains the full admissible class.

**Where it stops.** A general \(C^2\) shape may have no such finite-sheet continuation or critical ray. The perturbation argument gives neither a numerical allowable coefficient radius nor an explicit \(k_0\).

## Experiment 4. Check the angular cancellation independently

The [deterministic check](nonellipse_static_test.py) samples the physical boundary flux \(LL_s\), computes its Fourier coefficients by a discrete Fourier transform, and reconstructs \(H_s,H_\theta\) on 40 radial points for a grid of incidence angles assigned to one critical ray. It compares the resulting determinant to (3). For \((p,b)=(2,.02),(2,.49),(3,.14),(4,.24),(5,.19)\), the largest error divided by \(1+|\text{predicted determinant}|\) was \(3.65\times10^{-15}\). The smallest sampled bracket over these cases was \(0.0296049\) for \((2,.49)\).

**What worked.** The Fourier reconstruction starts from the flux of the original map, so it checks the mixed cosine coefficients, determinant signs and \(A^2\) cancellation independently of the analytic simplification.

**Where it stops.** These values check the static coefficients at sampled points. The compact-strip continuation and strict inequalities, rather than a sampled positive minimum, supply the proof for positive \(k\).
