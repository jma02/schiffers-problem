# Hausdorff-zero marks for arbitrarily many planar components

For each \(m\ge1\) there is a compact set \(F_m\subset\mathbb T=\mathbb R/\mathbb Z\) of Hausdorff dimension zero with the following property. A planar sound-soft obstacle with \(m\) disjoint smooth strictly convex solid components qualifies if each component has a nonanalytic supporting wall germ in every normal direction of an independently rotated or reflected copy of \(F_m\). **One prescribed traveling plane wave at any \(k>0\) distinguishes all qualifying obstacles**, with its full complex far field and without an upper bound on \(m\). Locations and positive scales are arbitrary. There are positive-curvature examples whose nonanalytic wall points have Hausdorff dimension zero and whose walls are analytic everywhere else.

## Choosing one direction for two different component counts

For a set \(S\) of positive digit positions let \(K(S)\) be the compact circle image of binary sequences with digit zero at every position in \(S\). Whenever \(S_1,\ldots,S_q\) are pairwise disjoint,
\[
             \bigcap_{i=1}^q(a_i+\sigma_iK(S_i))\ne\varnothing
             \qquad(a_i\in\mathbb T,\quad \sigma_i=\pm1).
\]
Indeed, use \(D(x)=2x\bmod1\) and fix a finite depth \(L\). At level \(r\in S_i\), choose the preimage \(D^{r-1}x\) of \(D^rx\) in the open semicircle \(D^{r-1}a_i+\sigma_i(0,1/2)\). The two preimages are antipodal. Choosing \(D^Lx\) off the finitely many forward images of the endpoints makes this backward choice possible at each active level. At the other levels either preimage works. The first \(L\) digits of each \(\sigma_i(x-a_i)\) now obey its constraints. The closed cylinder unions for these admissible prefixes are nested, and compactness gives the infinite intersection, including possible dyadic endpoints. [Binary cylinder proof](cantor-support-directions-for-independently-placed-components.md)

Give each count \(m\) labels \(0,\ldots,2m-1\). Assign each digit position \(r\) a label \(s_m(r)\) whose parity at a given \(r\) is the same for every \(m\). Set
\[
 S_{m,i}=\{r:s_m(r)=i\},\qquad F_m=\bigcup_{i=0}^{2m-1}K(S_{m,i}).
\]
For a pair of counts \(m,\ell\), give the first array's components distinct even labels modulo \(2m\) and the second's distinct odd labels modulo \(2\ell\). All assigned position sets are disjoint, also when \(m=\ell\). Hence every pair of independently placed arrays has a direction marked on all components. The periodic choice \(s_m(r)=r\bmod 2m\) already gives this result with \(\dim_H F_m=\dim_B F_m=1-1/(2m)\).

To obtain zero Hausdorff dimension, take \(L_0=0\), \(L_j=2^{2^j}\) for \(j\ge1\). Write \(j=2t+c+1\) with \(c\in\{0,1\}\). Throughout \(L_{j-1}<r\le L_j\), put
\[
                       s_m(r)=2(t\bmod m)+c .
\]
Each label for each count occurs on infinitely many whole blocks. At the end of such a block \(K(S_{m,i})\) is covered by at most \(2^{L_{j-1}}\) intervals of diameter \(2^{-L_j}\). For every \(s>0\) their total \(s\)-cost tends to zero since \(L_{j-1}/L_j\to0\). Taking a finite union proves \(\dim_H F_m=0\). The dependence on count is necessary for this intersection property. If every finite family of translates of one compact \(F\) intersected, compactness would give a point in every translate, forcing \(F=\mathbb T\). Finite intersections of affine copies of small sets on the real line have also been studied by Davies, Marstrand and Taylor, and by Molter and Yavicoli. [Small Sets Containing Any Pattern](https://arxiv.org/pdf/1610.03804)

For distinct equal-data candidates, delete common components geometrically and take the highest remaining support in the shared direction. The exposed wall germ there must be analytic by the planar directional comparison, which uses the original physical fields. That component carries a nonanalytic mark in this direction, a contradiction. To realize exactly the prescribed marks, take the smooth function flat on \(F_m\) and positive analytic on its complementary gaps, and use \(1-\varepsilon g\) as the support function. Small \(\varepsilon>0\) gives positive curvature. The inverse Gauss map is smooth and Lipschitz on the circle, so the resulting marked wall locus also has Hausdorff dimension zero. [Directional comparison](analytic-support-directions-order-the-one-wave-list.md) · [Support-function construction](cantor-support-directions-for-independently-placed-components.md)

## Sharp upper box dimension at a given Hausdorff dimension

For any compact \(K\subset\mathbb T\) such that every \(N\ge2\) translates intersect,
\[
             \dim_H K\ \ge\ (N-1)(1-\overline{\dim}_B K).
\]
The difference map \((z_1,\ldots,z_N)\mapsto(z_2-z_1,\ldots,z_N-z_1)\) sends \(K^N\) onto \(\mathbb T^{N-1}\). When the upper box dimension is less than one, choose \(b\) strictly between it and one. For any fine cover of the first coordinate by arcs of lengths \(r_j\), cover each remaining coordinate at that scale by \(O(r_j^{-b})\) arcs. The corresponding image boxes have sidelength at most \(2r_j\). Target volume forces \(\sum_j r_j^{(N-1)(1-b)}\gtrsim1\). Let \(b\) decrease to the upper box dimension. For upper box dimension one the stated bound is immediate. In particular any Hausdorff-zero choice above has upper box dimension one, already with \(N=2m\).

The bound is attained throughout the interval between the two constructions. Fix \(0\le p\le1\). Reserve positions \(r\) at which \(\lfloor pr\rfloor\) increases, and give the \(k\)-th reserved position label \(k\bmod 2m\). Give the remaining positions their whole-block labels as above. Parity still agrees across counts. With \(N=2m\), every label occupies at least \(pL/N-O(1)\) positions through depth \(L\). At the ends of its assigned blocks it occupies at least \((1-p+p/N)L-o(L)\) positions. Counting free digits gives respectively \(\overline{\dim}_B F_m\le1-p/N\) and \(\dim_H F_m\le p(1-1/N)\), the latter first for each mask and then for their finite union. Since \(N\) translates of \(F_m\) always intersect, the bound just proved forces equality in both estimates.

## Hausdorff-zero marked wall loci in every dimension

For every \(n\ge2\), the same one-wave result holds for smooth strictly convex components in \(\mathbb R^n\) under independent similarities, with compact Hausdorff-zero marks in \(S^{n-1}\). Put \(d=n-1\), \(\delta_0=1/4\) and \(\delta_j=2^{-L_j-3}\) for \(j\ge1\). Take a geodesic \(\delta_{j-1}/4\)-net with \(O(\delta_{j-1}^{-d})\) points on \(S^d\), and let \(U_j\) be the union of the closed \(\delta_j\)-balls about these points. Use the block label \(i_m(j)=2(t\bmod m)+c\) for \(j=2t+c+1\). The new masks and normal sets are
\[
     K_{m,i}=\bigcap_{j:\,i_m(j)=i}U_j,\qquad
     F_m=\bigcup_{i=0}^{2m-1}K_{m,i}.
\]
Along stages assigned to one label, the cover defining \(U_j\) has \(s\)-cost \(O(\delta_{j-1}^{-d}\delta_j^s)\to0\) for every \(s>0\). Thus \(\dim_H F_m=0\).

Assign the components of two arrays their even and odd labels as above. At stage \(j\) at most one constraint \(Q U_j\) is active, where \(Q\) is the orthogonal part of that component's similarity. Start from any closed geodesic \(\delta_0\)-ball. The rotated net has a center within \(\delta_{j-1}/4\) of the previous ball's center. Its \(\delta_j\)-ball lies both inside the previous ball and in \(Q U_j\). At unused stages retain the center and shrink the ball. A point in all the nested balls belongs to every assigned transformed mask. This proves the common-direction assertion. The smooth-wall directional comparison applies at every supporting normal in these dimensions. [Smooth hypersurface comparison](analytic-support-directions-order-the-one-wave-list.md)

To realize exactly these marks, the following support perturbation works for any nonempty compact nowhere-dense \(F\subset S^d\). Using chordal distance, choose \(2^{-j}\)-nets within \(F\) with at most \(C2^{jd}\) points for \(j\ge1\). Sum their uniform probability measures with weights \(2^{-j}\) to obtain a finite measure \(\mu\) on \(F\). At each \(v\in F\) and \(0<r<1\) a net with mesh between \(r/4\) and \(r/2\) contributes at least \(c r^{d+1}\) to \(\mu(B(v,r))\). Define off \(F\)
\[
 P(u)=\int_F |u-v|^{-(d+2)}\,d\mu(v),\qquad g(u)=e^{-P(u)} .
\]
For \(\eta=\operatorname{dist}(u,F)<1\), the radius-\(\eta\) ball around a nearest point yields \(P(u)\ge c/\eta\). Each derivative of \(P\) of order \(k\) is \(O_k(\eta^{-d-2-k})\). The integral is real analytic off \(F\), since the kernels there extend holomorphically to a common complex neighborhood of each \(u\), with locally uniform bounds. All derivatives of \(g\) decay faster than any power of \(\eta\), so extending \(g\) by zero gives a smooth flat function on \(F\), positive analytic everywhere else.

For small \(\varepsilon>0\), \(h=1-\varepsilon g\) satisfies \(\nabla_S^2 h+hI>0\) and defines a smooth positive-curvature body. Its inverse Gauss map \(u\mapsto h(u)u+\nabla_S h(u)\) is analytic away from \(F\). An analytic wall germ at a normal in \(F\) would give an analytic inverse Gauss map and analytic \(h\) there. Flatness and positivity arbitrarily nearby exclude this. The inverse Gauss map is Lipschitz on the compact sphere, carrying the Hausdorff-zero normal set onto the entire nonanalytic wall locus.
