# All incidence directions for disks on the boundary of their center hull

For a finite planar sound-soft disk array, at every positive wave number and every single incident traveling wave, the far field determines **every disk centered on the boundary of the convex hull of the centers**. This includes centers in the relative interior of a hull edge. Any array with no centers in the two-dimensional interior of its hull is therefore uniquely identified among all finite disk arrays, with arbitrary unknown count, orientations of rows, radii, and positive gaps. In particular this covers all collinear arrays for every incidence direction. General smooth rival bodies are outside this comparison class.

This proof uses the center-hull and individual continuation result from [the circle-reflection argument](two-circles-reflection.md). A separate proof for parallel incidence on a single row uses only real-variable reflection and the actual positive Volterra kernel. [Real-variable argument](collinear-disk-growth.md)

## Experiment 1. Two holomorphic traces on a supporting line

The convex hull \(H\) of the centers is intrinsic to the measured field. Choose a supporting line, identify it with the real \(x\)-axis and put \(H\subset\{y\le0\}\). Complex Cartesian characteristic variables are \(z=x+iy,\ \zeta=x-iy\). The continuation theorem provides pairwise disjoint compact carriers \(K_i\) in disks of radii \(b_i<a_i\) about the physical centers \(c_i\), all contained in \(H\). For any center having \(\operatorname{Im}c_i<0\), its \(K_i\) lies strictly below the chosen axis. Indeed, passing to the decreasing limits in the finite convex inversion recurrence gives

\[
 K_i=\operatorname{conv}\left(\{c_i\}\cup\bigcup_{j\ne i}I_i(K_j)\right).
\]

Continuity of inversion on the separated compact disks and Hausdorff continuity of finite convex hulls justify this limit. In \(I_i(y)=c_i+\tau(y-c_i)\), \(0<\tau\le\rho<1\) uniformly for all the fixed distinct disks. For \(y\in K_j\subset H\), \(\operatorname{Im}I_i(y)\le(1-\rho)\operatorname{Im}c_i<0\). In a singleton array take \(K_i=\{c_i\}\). Thus on the supporting line the only possible carriers lie in the pairwise disjoint intervals \([c_i-b_i,c_i+b_i]\) of those disks centered on the line. Here and below such \(c_i\) are real numbers.

The scattered field \(w\) extends intrinsically to a single-valued holomorphic solution on \(\mathbb H^+_z\times\mathbb H^-_\zeta\), with \(\partial_z\partial_\zeta w=-p w\), \(p=k^2/4\). For a verification choose pairwise disjoint smooth contours closely enclosing the individual \(K_i\) in the physical plane, all below height \(\epsilon\). The outgoing Green representation for \(w\) there uses the Hankel potential with squared distance \((z-y')(\zeta-\bar y')\), where \(y'\) is a source-contour point. On \(\operatorname{Im}z>\epsilon,\operatorname{Im}\zeta<-\epsilon\) these factors have no zeros and their branches are fixed from the real physical upper halfplane. Holomorphic continuation and uniqueness from the open totally real physical surface make the formulas for different \(\epsilon\) agree. Let \(\epsilon\downarrow0\). The same construction gives one-variable regular extension through any fixed real point outside the listed edge intervals, with the other variable at a fixed interior basepoint. This construction also proves the product field is identical for data-matching arrays.

Fix \(z_0\in\mathbb H^+\), \(\zeta_0=\bar z_0\), and set

\[
 F(z)=w(z,\zeta_0),\qquad G(\zeta)=w(z_0,\zeta),\qquad w_0=w(z_0,\zeta_0).
\]

For large arguments in their respective halfplanes, these scattered traces obey

\[
 |F(z)|\le e^{C(1+\sqrt{|z|})},\qquad
 |G(\zeta)|\le e^{C(1+\sqrt{|\zeta|})}.
\]

Use fixed enclosing contours with the basepoints separated from all branch factors. Outside a fixed large circle, the varying factor stays away from zero and its argument varies through a bounded range on its halfplane. The Hankel kernel with argument of order \(\sqrt{|z|}\), and the necessary first source derivative, have the displayed bound on the reached sheets; the source contour and its Cauchy data are fixed. A large half-circle joined to a fixed basepoint in the halfplane permits these estimates even when the varying characteristic argument approaches the real line far outside the enclosure.

For any disk with real center \(c\) and radius \(a\), the physical upper circle has zero total trace and its characteristic complexification satisfies

\[
 I(Z_i(\zeta),\zeta)+w(Z_i(\zeta),\zeta)=0,\qquad
 Z_i(\zeta)=c+\frac{a^2}{\zeta-c},\quad \zeta\in\mathbb H^- ,
\]

because \(Z_i(\zeta)\in\mathbb H^+\) and the identity theorem in the one variable \(\zeta\) applies to its physical upper semicircle. Agreement on an outward physical arc suffices. For an edge-centered disk that outward arc is accessible from above as the disk's own carrier is interior and all other carrier disks are disjoint; its upper neighborhood is connected to the physical exterior by continuation off the individual carriers from infinity. The same equation with \(z,\zeta\) exchanged holds for \(z\in\mathbb H^+\). Here \(I(z,\zeta)=\exp[ik(\bar d z+d\zeta)/2]\), using \(d=d_x+i d_y\) in these coordinates, up to a constant of modulus one from a translation.

**What worked.** Separate characteristic traces keep the plane exponential of order \(e^{C|z|}\) at infinity, while any compact outgoing Green representation has only \(e^{C\sqrt{|z|}}\) growth with the opposite characteristic held fixed.

## Experiment 2. Exact trace formula and its Volterra kernel

Write \(R(u,v)=\sum_{m\ge0}(-puv)^m/(m!)^2\), \(Z=z-z_0\), \(V=\zeta-\zeta_0\). The characteristic rectangle solution gives

\[
 \begin{split}
 w(z,\zeta)={}&F(z)+G(\zeta)-w_0R(Z,V)\\
 &+\int_{z_0}^z R_u(z-s,V)F(s)\,ds
 +\int_{\zeta_0}^\zeta R_v(Z,\zeta-t)G(t)\,dt .
 \end{split}
\]

Indeed before integration by parts this is \(w_0R(Z,V)+\int R\,F'+\int R\,G'\). It satisfies the equation and both traces, and uniqueness of the characteristic rectangle equation follows by Picard iteration. Integrals may use any paths in the appropriate open halfplane. The entire series gives the bounds

\[
 |R(u,v)|\le e^{2\sqrt{p|uv|}},\quad
 |R_u(u,v)|\le p|v|e^{2\sqrt{p|uv|}},\quad
 |R_v(u,v)|\le p|u|e^{2\sqrt{p|uv|}} .
\]

Put \(\zeta=x-ih,\ z=Z_i(\zeta)\) in the formula and use the zero-circle identity. Choose \(H>0\) fixed. In the last integral take a path first from \(\zeta_0\) to \(x-iH\) in a compact subset of the lower halfplane for \(x\) in a fixed finite interval, then vertically to \(x-ih\). Isolating \(G\) gives

\[
 G(x-ih)=f_x(h)+\int_h^H L_x(h,s)G(x-is)\,ds .
\]

The possibly complex kernel obeys

\[
 |L_x(h,s)|\le p|Z_i(x-ih)-z_0|
          \exp\{2\sqrt{p|Z_i(x-ih)-z_0|(s-h)}\}.
\]

The forcing \(f_x\) is \(-I(Z_i(x-ih),x-ih)\) plus the remaining known \(F\), \(R\), \(F\)-path integral, and the initial compact \(G\)-path integral. The sign of the vertical kernel does not enter the estimates.

**What worked.** The unknown \(G\) at the current small height appears with unit coefficient. Earlier values on its vertical path enter through a bounded Bessel-series kernel. This permits growth estimates without assuming a sign of any oscillatory trace.

## Experiment 3. Both sharp rates at a true center

Define the two intrinsic upper semicontinuous rates

\[
 A_-(x)=\limsup_{x'\to x,\ h\downarrow0} h\log^+|G(x'-ih)|,\qquad
 A_+(x)=\limsup_{x'\to x,\ h\downarrow0} h\log^+|F(x'+ih)|.
\]

At every edge-disk center \(c\) of radius \(a\) they are exactly

\[
 A_-(c)=\tfrac{k a^2}{4}(1-d_x),\qquad
 A_+(c)=\tfrac{k a^2}{4}(1+d_x).
\]

For \(A_-\), set \(b=ka^2(1-d_x)/4\). For \(x=c+\tau h\) the phase satisfies

\[
 h\log|I(Z_i(x-ih),x-ih)|
 =\tfrac{k a^2}{2}\frac{d_y\tau-d_x}{1+\tau^2}+O(h)
\]

uniformly for \(x\) in a fixed bounded interval. The maximum over real \(\tau\), with limiting zero allowed, is \(b\). For \(b>0\) it is attained at a finite \(\tau\). The calculation for \(A_+\) reverses the sign of the rational expression.

Take \(H\) and the horizontal window around \(c\) small enough that \(|Z_i(x-ih)|\) exceeds a fixed large enclosure for all \(0<h\le H\) in this window. All the non-plane terms of \(f_x(h)\) are bounded by \(\exp(C/\sqrt h)\), after increasing \(C\). To see this use \(|Z_i|\le C/h\), the bounds of Experiments 1–2, and a path for the \(F\) integral of length \(O(1+|Z_i|)\). The path can first reach a large fixed upper semicircle from \(z_0\) and then stay outside the enclosure up to \(Z_i\); on its long part \(|F|\le\exp(C\sqrt{|Z_i|})\). Its fixed part remains a positive distance from the real axis. The initial \(G\) path is compact at positive height. Polynomial factors in \(1/h\) can be absorbed in this bound.

For every fixed \(b'>b\) use the weight \(e^{b'/h}\). The vertical kernel satisfies

\[
 \lim_{h\downarrow0}\sup_x\int_h^H|L_x(h,s)|
                 e^{b'/s-b'/h}\,ds=0 .
\]

On \(h\le s\le2h\), bound \(|L|\le C/h\) and use \(b'/s-b'/h\le-b'(s-h)/(2h^2)\), giving \(O(h)\). On \(s\ge2h\) the negative term is at most \(-b'/(2h)\), beating \(C h^{-1}e^{C/\sqrt h}\). The weighted equation therefore bounds \(|G|e^{-b'/h}\) uniformly in the center window. More explicitly, restrict to \(h\ge h_{\min}>0\) and take its supremum there. For sufficiently small \(h\) the kernel coefficient is at most \(1/2\); the complementary fixed positive heights are bounded by compactness. The resulting bound is uniform as \(h_{\min}\downarrow0\). Thus \(A_-(c)\le b\).

If \(b>0\) and \(A_-(c)<b\), there is a smaller window and some \(0<b''<b\) on which \(|G(x-is)|\le C e^{b''/s}\). Values at greater height on the fixed vertical path are bounded. At a maximizing finite \(\tau\), the whole vertical integral and \(G(x-ih)\) are then \(O(\exp(b''/h+C/\sqrt h+O(|\log h|)))\). All other non-plane terms have sublinear exponential order. These terms cannot balance the incident wave of modulus \(\exp(b/h+O(1))\) in the zero-circle identity. This proves equality. When \(b=0\), nonnegativity and the upper bound suffice. Interchanging \(z,\zeta\) proves the other exact rate.

**What worked.** Sharp lower growth follows from the noncancellation of a plane exponential against a vertical integral of hypothetically smaller exponential type. One of the two characteristic center rates is always positive, including at normal incidence.

## Experiment 4. Transfer the rate at a point away from a center

At a noncentral \(x\) in its shrunken disk interval set \(r=|x-c|>0,\ x^*=c+a^2/(x-c)\). Then

\[
 A_-(x)\le \frac{r^2}{a^2}A_+(x^*),\qquad
 A_+(x)\le \frac{r^2}{a^2}A_-(x^*).
\]

Here the rates are finite, as justified below. In a small fixed window of \(x\), \(Z_i(x'-ih)\) is bounded and tends to \(x^*\) as \((x',h)\to(x,0)\), with height

\[
 h'=\frac{a^2h}{(x'-c)^2+h^2},\qquad h'/h\to a^2/r^2.
\]

All vertical \(G\)-kernels are uniformly bounded. Take the path of the \(F\) integral first to a fixed positive height above \(\operatorname{Re}Z_i\), then vertically to its target. All kernels there are also bounded. In an arbitrarily small window of \(x^*\), \(|F(u+iv)|\le C_\epsilon\exp((A_+(x^*)+\epsilon)/v)\) at small height, and the portion of the path at larger height is bounded. Therefore, uniformly upon shrinking the \(x\)-window and \(H\),

\[
 |f_{x'}(h)|\le C_\epsilon
   \exp\left(\frac{(A_+(x^*)+\epsilon)(r^2/a^2+\epsilon)}h\right).
\]

Bounded-kernel Volterra iteration or Gronwall on \([h,H]\) gives the same exponential bound for \(G(x'-ih)\): earlier \(s\ge h\) only decreases that exponential. Send \(\epsilon\) to zero. The reverse transfer follows by exchanging the variables.

For a noncircularity check on finiteness, let \(M(h)\ge1\) be the supremum of both one-variable trace moduli at heights from \(h\) to a fixed \(H\) in a sufficiently long finite horizontal interval. The center neighborhoods in Experiment 3 already satisfy \(\log^+|F|+\log^+|G|\le C/h\), and points outside slightly enlarged shrunken intervals have bounded traces down to the real line on compact horizontal sets. In the remaining windows \(r\) stays uniformly away from zero and \(r<a\) by a fixed margin. For all sufficiently small \(H\), \(Z_i(x'-is)\) then has height at least \(\Lambda s\) for \(s\le H\) with one fixed \(\Lambda>1\). Its real coordinate stays bounded; choose the original finite \(M\)-interval to contain all these inverse windows. That enlargement requires no new estimates, as traces are regular outside the finitely many edge intervals. The same vertical-path argument without assuming any prior exponential rate gives \(|f_{x'}(s)|\le C(1+M(\Lambda h))\) for \(s\ge h\); input heights exceeding the fixed \(H\) are simply compactly bounded. Ordinary bounded-kernel Gronwall in these noncentral windows yields

\[
 M(h)\le C e^{C/h}+C M(\Lambda h).
\]

Iteration to fixed height proves \(\log M(h)\le C'/h\); the far fixed-height compact bounds also initialize this when \(\Lambda h>H\). Thus all rates used in the transfer are finite without an a priori growth assumption at interior singularities.

**What worked.** Circle inversion relates one chirality to the other, with height amplification \(a^2/r^2>1\). The characteristic coordinate reaches a single inverse real point, so no assumption on the arrangement of hidden singularities within its interval is required.

## Experiment 5. Sharp depth envelope and two containments

Put \(A=\max(A_+,A_-)\), \(B=\tfrac k4(1+|d_x|)>0\). At every edge center \(A(c_i)=B a_i^2\). Away from the shrunken intervals \(A=0\) by regular extension. Maximize the upper semicontinuous quotient \(A(x)/(a_i-|x-c_i|)^2\) over the compact edge intervals; their depths are positive there. A positive maximum cannot occur at a noncenter. Indeed the transferred point \(x^*\) is outside the tested disk, and a positive rate there places it in another edge disk, say \(j\). With \(s=|x^*-c_i|=a_i^2/r\), strict mutual separation gives \(a_j-|x^*-c_j|<s-a_i\). Therefore

\[
 \frac{r^2}{a_i^2}\big(a_j-|x^*-c_j|\big)^2
  <\frac{r^2}{a_i^2}(a_i^2/r-a_i)^2=(a_i-r)^2.
\]

The transfer would make the quotient at a positive noncentral maximizer strictly less than its global maximum. Hence its maximum is \(B\), attained at centers. This yields \(A(x)\le B(a_i-|x-c_i|)^2\) inside each edge disk.

For a data-matching array apply its own continuation carriers on the same measured hull and the same supporting line and coordinate basepoints. Its two intrinsic rates coincide with these. At every true edge center the common exact value \(Ba_i^2\) forces the center into a rival edge disk with radius \(a_j'\ge a_i+|c_i-c_j'|\). Thus every true edge disk is contained in a rival edge disk. In reverse every rival edge disk is contained in a true edge disk. Pairwise disjointness forces paired disks to be identical. Apply the conclusion to every supporting hull edge. If all true centers are on its boundary, any extra rival disk would be disjoint from every true obstacle and hence a complete zero circle in a regular region of the actual true field. The resulting finite regular Bessel-mode continuation decays at infinity and contradicts the incident plane wave, as in §5 of the linked center-hull proof. A singleton is covered there as well.

**What worked.** The direction-dependent growth constants are the same for every disk in both possible arrays and are attained at each true center. Their nonzero maximum turns two depth estimates into exact disk containments. **Where the argument stops.** When a center is strictly inside a two-dimensional hull, its own line need not bound a carrier-free characteristic halfplane for the common data. Subtracting known physical fields alone need not produce such a halfplane for the residual.
