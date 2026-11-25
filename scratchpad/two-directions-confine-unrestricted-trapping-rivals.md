# Two prescribed directions confine even unrestricted rivals of a trapping obstacle

Fix a nonempty bounded smooth sound-soft obstacle \(K\subset\mathbb R^n\), \(n\ge2\), with connected exterior, and fix an origin. Its exterior may trap rays. The rivals below are arbitrary bounded \(C^2\) obstacles with connected exterior. They may have any number of components, any curvature and any initial diameter. Use fixed length units and put \(\alpha=(n-1)/2\).

* For one plane wave, every rival with identical complex far field lies in \(B_{C_K k}\) for \(k\ge1\), uniformly in incidence.
* For two prescribed **distinct** directions, every simultaneous rival lies in
\[
             B_{C k^{\alpha/(\alpha+2)}}=
             B_{C k^{(n-1)/(n+3)}} ,\qquad k\ge1 .
\]
The constant depends on \(K\) and the separation of the two directions. Antipodes are allowed. The exponents are \(1/5\) in the plane and \(1/3\) in space.

The estimates control the location of a remote candidate by the fixed *true* geometry alone. All the data in each assertion are taken at the one stated frequency. The proof only uses the exterior resolvent away from the true obstacle and a tangent calculation at an exposed rival point.

## Replacing the physical obstacle by a uniformly bounded distant source

For \(k\) large, choose a fixed annulus far enough out that the Cardoso–Vodev two-sided exterior cutoff estimate for the Dirichlet resolvent holds on a wider annulus. In physical units the localized \(L^2\)-operator norm is \(O(k^{-1})\). Both the source and the output cutoffs lie outside the radius required by their estimate. [Cardoso and Vodev, (1.5) and Theorem 1.1](https://doi.org/10.4153/CMB-2004-050-3)

Let \(P=e^{ikd\cdot x}\) and \(U=P+w\) be the physical total of \(K\). Subtract from \(U\) an incident wave multiplied by a smooth radial cutoff equal to zero inside the annulus and one outside. The difference is outgoing with homogeneous Dirichlet data and forcing of \(L^2\) norm \(O(k)\) supported on that distant annulus. Thus \(w\) has \(L^2\) norm \(O(1)\) on a fixed distant annulus, uniformly in \(d\), and gradient \(O(k)\) on a slightly smaller one by interior Caccioppoli. Multiply \(w\) by another cutoff equal to zero in the interior and one farther out and extend by zero to \(\mathbb R^n\). The resulting free outgoing solution has a commutator source \(g=g_{k,d}\) supported in a fixed annulus in \(B_A\), with \(\|g\|_1\le Ck\). Up to a choice of sign included in \(g\), for \(|x|\ge2A\)
\[
                     w(x)=\int\Phi_k^+(|x-y|)\,g(y)\,dy .
\]
In particular \(|w(x)|\le C B\), where \(r=|x|\) and \(B=(k/r)^\alpha\), by the usual large-argument Hankel expansion. Increase the constants to cover a compact band \(1\le k\le k_0\) by continuity of the fixed direct problem.

At a farthest point \(p\) of a rival the outer radial ray is free, so for \(r=|p|>2A\) the physical total of \(K\) vanishes at \(p\) and on the nearby exposed rival wall. Its scattered field consequently has modulus one there. The one-wave enclosure follows.

Write \(N=x/r,\ v=(x-y)/|x-y|\), and set \(W=e^{-ikr}w\). Factoring \(e^{ik|x-y|}\) from the kernel leaves an amplitude with symbol bounds \(C_j k^{(n-3)/2}r^{-\alpha-j}\) after \(j\) radial derivatives. Uniformly over all unit vectors \(\tau\), this gives
\[
\begin{split}
 k^{-1}|\nabla W|&\le C B/r,\\
 k^{-1}|\partial_N W|&\le C B(r^{-2}+(kr)^{-1}),\\
 k^{-2}|\partial_{\tau\tau} W|&\le C B/r^2 .
\end{split}                                                     \tag{1}
\]
The second derivatives here are ordinary Cartesian derivatives along a fixed vector at \(x\). For the modulated kernel the phase is \(|x-y|-r\), with gradient \(v-N=O(1/r)\) and full Hessian \(O(r^{-2})\), by differentiation of the two distances and \(|y|\le A\). Its radial derivative gains one power since \(1-v\cdot N=|v-N|^2/2\). The differentiated amplitude has the preceding symbol bounds. These inequalities require no estimate on the conormal at the physical wall of \(K\).

## The first and second tangent constraints

For two distinct directions \(d_1,d_2\), take finitely many normals \(e\) positively spanning \(\mathbb R^n\), none parallel to \(d_1-d_2\). At a maximizing point of \(e\cdot x\) on the rival, with \(e\cdot x>A\), the outward ray and nearby exterior side are accessible. For both waves \(w_j=-P_j\) and the tangential gradients of the totals vanish. Hence (1) implies
\[
 |\Pi_{e^\perp}(d_j-N)|\le CB/r,\qquad
 |\Pi_{e^\perp}(d_1-d_2)|\le 2CB/r .
\]
Here \(r>2A\) can be assumed whenever the desired support bound fails. Each of the finitely many left sides in the second inequality is strictly positive. This bounds every tested support height by \(C k^{\alpha/(\alpha+1)}\); positive spanning bounds the whole rival by a ball of the same order.

For the sharper result keep the same finite set of support normals. At any of their maximizing points sufficiently high above the true obstacle, at least one of the two incident directions \(d\) has \(|\Pi_{e^\perp}(d-N)|\ge c_0>0\), by the triangle inequality applied to the fixed difference \(d_1-d_2\). Take \(\tau\) parallel to this projection. Then \(1-d\cdot N=|d-N|^2/2\ge c_0^2/2\). Write \(F=e^{-ikr}U\), \(P_0=e^{-ikr}P\) and put
\[
 E=B(r^{-2}+(kr)^{-1})+(kr)^{-1}.
\]
Since \(F=P_0+W\), \(|P_0|=1\) and the plane phase after modulation is \(d\cdot x-r\), (1) gives
\[
 \frac{\partial_N F}{kP_0}=i(d\cdot N-1)+O(E),\qquad
 \frac{\partial_{\tau\tau} F}{k^2P_0}=-((d-N)\cdot\tau)^2+O(E).
\]
A unit speed \(C^2\) wall curve with tangent \(\tau\) yields \(\partial_{\tau\tau}F=\lambda\partial_e F\) for a **real** \(\lambda\), since \(F\) and its tangential derivatives vanish there. Also \(\partial_NF=(N\cdot e)\partial_e F\). Consequently the imaginary part of the second normalized quantity times the conjugate of the first must vanish. Its leading magnitude is \(((d-N)\cdot\tau)^2(1-d\cdot N)\ge c_0^4/2\). Therefore \(E\) stays bounded away from zero. If \(r\ge C k^{\alpha/(\alpha+2)}\) with a sufficiently large constant, \(B/r^2\) is too small. The one-wave bound gives \(r\le C_K k\), so \(B/(kr)\le C_K B/r^2\), and \((kr)^{-1}\) is also small. This contradiction at the finitely many support maxima proves the sharper radius without any rival curvature bound.

## Number of candidates

With any two distinct anchor waves, the number of simultaneous **connected** candidates is at most \(C(1+k)^{2n(n+1)/(n+3)}\). For candidates of at most \(c\) components, the comparison tree bounds their number by \(\sum_{j=0}^{\min(c,p)}{p\choose j}\) with \(p\le C(1+k)^{2n(n+1)/(n+3)}\). Indeed one can use the tree for the first measured column restricted to this subfamily, since all of them now fit in the smaller enclosure. Each disjoint charged Dirichlet chamber costs at least \(c_n k^{-n}\) in volume. The same exponent bounds a sufficient total number of distinct measured directions including the anchors: a nonempty discrepancy pocket in the common ball would otherwise support more independent shell modes at \(k^2\) than the Dirichlet counting function of the ball through that energy. This last number and the localization constants still depend on the fixed true obstacle. [Comparison tree and component count](finite-list-component-and-wall-audit.md) · [Classical discrepancy pocket bound](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)
