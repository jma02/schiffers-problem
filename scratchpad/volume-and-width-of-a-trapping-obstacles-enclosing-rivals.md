# An all-frequency volume and width bound for closing a zero wall around a trapping obstacle

Fix a nonempty bounded smooth sound-soft solid \(K\) with connected exterior in \(\mathbb R^n\), \(n\ge2\), and an origin in \(K\). Let \(O\) be any bounded \(C^2\) sound-soft solid with connected exterior strictly enclosing \(K\). Put \(L=\max_{x\in O}|x|\). Equality of their full complex far fields for one traveling plane wave at \(k>0\) implies
\[
                          |O|\le C_K(1+L).                                      \tag{1}
\]
In dimensions two and three every convex matching enclosure lies within distance \(C'_K\) of the **forward half-ray** \(\{td:t\ge0\}\). Two distinct fixed incidences confine all simultaneous convex enclosing rivals to a frequency-independent ball. [Proof of the directional bound](#in-dimensions-two-and-three-the-tube-follows-the-forward-incident-ray)

The constant in (1) works simultaneously over all \(k,d,O\), including when the exterior of \(K\) traps rays. The outer wall can have arbitrarily large curvature or perimeter. A convex matching \(O\) has **bounded inradius** and lies within a tube of radius \(C'_K\) about a line, however long it is.

There is a scale-invariant version uniform over inner obstacles. If \(K\subset\overline B_b(c)\) is smooth and star-shaped about some point, then
\[
              |O|\le C_n b^{n-1}\big(b+\max_O|x-c|\big).                        \tag{2}
\]
In particular \(r_{\rm in}(O)\le C'_n b\) for every convex matching enclosure, including translated enclosures of extreme eccentricity. Every single plane wave at every positive frequency separates every pair violating that inequality. The larger solid may instead be star-shaped with respect to every point in a ball of radius greater than \(C'_n b\).

## Linear growth of scattered energy outside a fixed ball

Write \(P=e^{ikd\cdot x}\) and \(U=P+w\) for the native inner total. Work at \(k\ge k_*>0\). On a fixed distant annulus \(a<|x|<a+1\) one has
\[
                \int\big(|w|^2+k^{-2}|\nabla w|^2\big)\,dx\le M_K              \tag{3}
\]
uniformly in \(k,d\). At large \(k\), put the derivatives of an incident cutoff in a distant annulus as well. Subtracting this cutoff times \(P\) from \(U\) gives an outgoing Dirichlet field with forcing of \(L^2\) size \(O(k)\). The two-sided exterior cutoff resolvent bound \(O(k^{-1})\) applies with both cutoffs sufficiently far from \(K\). Interior Caccioppoli on a slightly smaller annulus bounds the scaled gradient. A compact positive frequency band follows by continuity of the fixed forward problem. [Cardoso and Vodev, (1.5) and Theorem 1.1](https://doi.org/10.4153/CMB-2004-050-3) · [Incident cutoff construction](two-directions-confine-unrestricted-trapping-rivals.md)

For each \(k,d\) some radius \(s\in[a,a+1]\) has spherical integral of the density in (3) at most \(M_K\). Its spherical integral stays bounded for all \(r\ge a+1\). Indeed each of \(w,k^{-1}\partial_j w\) is a scalar outgoing solution there. For its component of spherical harmonic degree \(m\), the spherical surface integral of the squared modulus at \(r\) is a nonnegative modal constant times \(r|H^{(1)}_\nu(kr)|^2\), where \(\nu=m+(n-2)/2\). For \(\nu\ge1/2\), \(x|H^{(1)}_\nu(x)|^2\) is nonincreasing. To verify it, substitute \(y=x\sinh t\) in Nicholson's formula. The resulting integral has weight \(8K_0(2y)/\pi^2\) and factor \(\cosh(2\nu t)/\cosh t\), with \(t=\operatorname{arsinh}(y/x)\). This factor increases with \(t\) because \(2\nu\tanh(2\nu t)\ge\tanh t\). The only other order needed is zero. There \(x|H^{(1)}_0(x)|^2\) is positive and bounded above and below for \(x\ge k_*a\), by continuity and its nonzero large-argument limit. Sum by orthogonality and integrate in \(r\). This gives
\[
     \int_{a+1<|x|<L}\big(|w|^2+k^{-2}|\nabla w|^2\big)\,dx\le C_K L.          \tag{4}
\]
[Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Large-argument Hankel expansion](https://dlmf.nist.gov/10.17.E5)

## Flux in sections of the actual rival

Choose an orthonormal basis \(e_1,\ldots,e_n\) with \(d\cdot e_i=1/\sqrt n\), by rotating the diagonal unit vector to \(d\). Use both signs of each basis vector as normals \(v\). Fix \(A>a+1\) larger than the radius of \(K\). For \(D_v=O^\circ\cap\{v\cdot x>A\}\), the divergence-free current \(J=k^{-1}\operatorname{Im}(\overline U\nabla U)\) obeys
\[
                              \int_{D_v}v\cdot J=0.                             \tag{5}
\]
The outer boundary carries the zero trace of the inner physical total by Rellich's lemma, strict nesting and connected exterior. Test the current with \((v\cdot x-A)_+\) in \(O^\circ\setminus K\). This weight vanishes near \(K\) and the outer current is zero. Smooth approximation of the Lipschitz weight also proves (5) when the cutting plane is tangent to the wall.

For \(q=|D_v|\) and \(E=\int_{D_v}(|w|^2+k^{-2}|\nabla w|^2)\), expand (5) into incident, mixed and scattered terms. The incident term has absolute value \(q/\sqrt n\). The absolute values of the other terms sum to at most \(2\sqrt{qE}+E/2\). Hence \(q\le C_n E\). Every point outside \(B_{\sqrt n A}\) belongs to one of the \(2n\) caps. Estimate (4) bounds the sum of their energies by \(2n C_K L\). Adding the fixed central ball proves (1) for \(k\ge k_*\).

For sufficiently small \(k_*\) the Bessel capacity of \(kK\) is below the dimensional one-wave uniqueness threshold at \(0<k<k_*\). Indeed it is bounded by the capacity of a ball whose radius tends to zero, which tends to zero in every \(n\ge2\). This completes the all-frequency assertion. [One-sided small-capacity theorem](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

For (2) scale to \(b=1,c=0\). The small-frequency threshold depends only on \(n\). At \(k\ge k_*(n)\) the star-shaped multiplier gives (3) with a common annulus and constant. In the forced estimate center the multiplier at a star center in \(B_1\). Its inner boundary term has favorable sign and the constants depend only on the enclosing radius and the positive lower bound on \(k\). The fixed-cutoff forcing is \(O(1+k)\). No lower inradius or derivative bound is needed. The radial and cap proofs now give dimensional constants, and scaling back gives (2). [Star-shaped multiplier identity with radius-only constants](convex-silhouettes-without-curvature-bounds.md)

## Inradius and distance from a diameter

Let \(T=\operatorname{diam}O\). For (1), \(L\le T\) since the origin belongs to \(O\). For (2), \(L\le T+b\) because \(O\) contains a point of \(K\). If \(O\) contains a ball of radius \(r\) and is convex, some point of \(O\) lies at distance at least \(T/2\) from its center. The cone from the point to the equatorial \((n-1)\)-disk of that ball perpendicular to the line of centers has volume at least \(\omega_{n-1}r^{n-1}T/(2n)\). For this argument it suffices that the entire ball consists of star centers. Compare with (1) or (2), using \(r\le T/2\) at small diameters. This proves both inradius conclusions.

For the tube assertion choose diameter endpoints \(x,y\). If \(z\in O\) has distance \(s>0\) from their line, their triangle has area \(Ts/2\). Fix a ball of radius \(r_0>0\) inside \(K\) and take its \((n-2)\)-disk on the affine plane through its center perpendicular to the triangle plane. The midpoints of pairs from the triangle and the disk fill a product of volume \(2^{-n}\omega_{n-2}r_0^{n-2}Ts/2\) inside the convex \(O\), with \(\omega_0=1\). Bound \(s\) by (1) when \(T\ge1\), and by \(T\) otherwise. For planar star-shaped \(K\) the factor \(r_0^{n-2}\) drops out, so (2) gives a strip of width \(C b\) independent of the geometry of \(K\).

The bounds leave open strictly nested candidates of comparable inradius and nonconvex outer solids of small volume relative to their reach.

## In dimensions two and three the tube follows the forward incident ray

There is a stronger directional conclusion for every convex matching enclosure of the same arbitrary fixed \(K\) in \(n=2,3\):
\[
     \sup_{p\in O}\big|p-|p|d\big|\le C''_K
             \qquad\text{at every }k>0,\ d\in S^{n-1}.                       \tag{6}
\]
Thus two fixed distinct incident directions \(d_1,d_2\) confine every simultaneous convex enclosing rival to \(B_{2C''_K/|d_1-d_2|}\) at every frequency. This follows by applying (6) twice and subtracting the corresponding forward vectors. No quantitative assumption on ray trapping in the inner exterior is used. For one wave (6) leaves a possible long extension in the forward direction.

Take \(k\ge k_*>0\) as above. Cut \(w\) off in a fixed distant annulus in which (3) holds, keeping it unchanged on the outside. The cutoff field is a free outgoing potential with source \(g\) supported in \(B_A\) and \(\|g\|_1\le C_K k\). Its commutator source involves only first derivatives of the cutoff and field and second derivatives of the cutoff. Enlarge \(A\) as needed. For \(r\) large the outgoing kernel is \(e^{ikr}a(k,r)\) with
\[
 |a(k,r)|+r|\partial_r a(k,r)|\le C k^{(n-3)/2}r^{-(n-1)/2}.
\]
This is the fixed-order Hankel expansion in the plane and the exact spatial outgoing Green function. At a farthest point of the outer wall \(|w|=1\), so \(L\le C_K k\) when \(L\) is large. [Distant source and one-wave radial bound](two-directions-confine-unrestricted-trapping-rivals.md)

Fix \(p\in O\) with \(l=|p|\) large and put \(u=p/l\). Section \(O\) by any plane through the segment \([0,p]\), using coordinates \(su+tv\) with \(v\) unit and perpendicular to \(u\). Let \(g_0(s)\) be the largest \(t\) on this section for \(0<s<l\). This is a concave function, and its graph lies on the actual outer wall. The convex enclosure lies in the fixed-width tube around its diameter line proved above. Both 0 and \(p\) lie in this tube, so that line makes angle \(O(1/l)\) with the unoriented \(u\)-line. Also \(su\) lies in the tube on \(0\le s\le l\). Projecting \(g_0(s)v\) perpendicular to the diameter line gives \(|g_0(s)|\le C_K\). Consequently on \(I=(l/3,2l/3)\) one has \(\|g'_0\|_\infty+\operatorname{Var}_I(g'_0)\le C_K/l\), by the secant bounds for a bounded concave function. No derivative of the second fundamental form occurs.

Write \(x(s)=su+g_0(s)v\) and \(t=|d-u|\). For \(y\in B_A\) put \(\theta=(x-y)/|x-y|\) and \(\phi_y=|x-y|-d\cdot x\). Uniformly on \(I\),
\[
 |\theta-u|\le C_K/l,\qquad
 |\theta'|\le C_K/l^2,\qquad
 |u\cdot\theta'|\le C_K/l^3\quad\text{a.e.}
\]
Indeed \(\theta'= (I-\theta\otimes\theta)x'/|x-y|\), \(x'=u+O(1/l)\), and \(\theta\cdot\theta'=0\). Since \(u\cdot\theta=1-\tfrac12|u-\theta|^2\) and \(1-u\cdot d=t^2/2\), these estimates give
\[
 \left|\phi'_y-\tfrac12 t^2\right|\le C_K(t/l+l^{-2}),\qquad
 \operatorname{Var}_I(\phi'_y)\le C_K(t/l+l^{-2}).
\]
For the variation use \(\phi'_y=u\cdot(\theta-d)+g'_0 v\cdot(\theta-d)\), the preceding derivative bounds and the variation estimate for \(g'_0\). If \(lt\) is below a sufficiently large fixed constant, (6) already holds at \(p\). Otherwise \(\phi'_y\ge t^2/4\) a.e. and \(\|1/\phi'_y\|_\infty+\operatorname{Var}_I(1/\phi'_y)\le C_K/t^2\).

Choose a nonnegative \(\zeta\in C_c^\infty((1/3,2/3))\) with integral one. The amplitude \(b_y(s)=l^{-1}\zeta(s/l)a(k,|x(s)-y|)\) has supremum plus variation at most \(C k^{(n-3)/2}l^{-(n+1)/2}\). Since \(w(x(s))e^{-ikd\cdot x(s)}=-1\), integrate this wall identity against \(l^{-1}\zeta(s/l)\). In the free-source representation integrate once in \(s\) using \((e^{ik\phi_y})'=ik\phi'_ye^{ik\phi_y}\). Bounded-variation integration by parts costs at most \(k^{-1}\operatorname{Var}(b_y/\phi'_y)\). The result, after using \(\|g\|_1\le C_K k\), is
\[
            1\le C_K\,t^{-2} k^{(n-3)/2}l^{-(n+1)/2}.                       \tag{7}
\]
In dimension three (7) gives \(lt\le C_K\). In dimension two it gives \(lt\le C_K(l/k)^{1/4}\), also bounded since \(l\le L\le C_K k\). This proves (6). The pointwise estimates only require \(l\) sufficiently large. The low-frequency interval was excluded above and bounded \(l\) is absorbed into the constant.

For the planar star-shaped class in (2), the forward tube radius in (6) is at most \(C b\), with an absolute constant and forward ray starting at \(c\). To see uniformity, translate the origin first to a star center \(o\in K\), which puts \(K\subset B_{2b}(o)\), and scale by \(b\). The distant source, its \(L^1\) estimate, the strip width, and the low-frequency threshold are now all uniform. The side test depends only on these bounds. Moving its origin back from \(o\) to \(c\) costs at most \(2|o-c|\le2b\) by the reverse triangle inequality. In particular at every frequency two fixed distinct waves confine every such convex enclosing rival within distance \(Cb/|d_1-d_2|\) of \(c\).
