# Counting bounded native chambers by radial zeros of the scattered modulus

Let a planar native sound-soft obstacle \(D\) fit in a disk of radius \(R\), and put \(A=\max(1,kR)\). The number \(b(D)\) of bounded connected components of the complex-nonzero set of its physical total field satisfies
\[
 b(D)\le C A^4\log(2+A).
\]
Consequently the number of matching candidates containing \(D\) is at most \(2^{C A^4\log(2+A)}\). The proof counts zeros of a single holomorphic radial function on each ray. It only uses the native obstacle's size, and each ray count can also be applied directly to measured multipoles. For the full list allowing unordered rivals the radial current test gives a sixth-power bound. [Radial current and full list](193-radial-current.md)

## A weighted count of radial pressure zeros

Scale to \(k=1\), center the disk at zero, and write \(U=e^{id\cdot x}+w\). Use \(c=64A\), \(m=64\lceil c^2\rceil\), \(t=m+1\), \(G=64t^2\), and \(a=512t\). The uniform outgoing expansion supplies coefficients \(b_n\) with \(\|b\|_2=S\le\sqrt{2m+1}+2\), and estimates \(|b_{\pm n}|\le (1+S)D_0 c^n/n!\) for \(n\ge t\), where \(D_0 c^t/t!<1/8\). Also \(|w|\le1/2\) for \(r\ge G\). [Uniform coefficient estimates](191-all-size-planar-list.md)

Fix a real polar angle \(\theta\). Let \(W_+(z)=\sum b_n H_{|n|}^{(1)}(z)e^{in\theta}\) and \(W_-(z)=\sum\overline{b_n} H_{|n|}^{(2)}(z)e^{-in\theta}\). Then \(h(z)=W_+(z)W_-(z)-1\) is holomorphic on \(\Re z>a\), and every zero of \(U\) on the real ray gives a zero of \(h\). The phases of the outgoing and incoming Hankel waves cancel in this product.

For integer \(n\ge0\) and \(\Re z>0\), with the principal square root, one has the uniform bound
\[
 \big|\sqrt z\, e^{\mp iz}H_n^{(1,2)}(z)\big|
 \le \sqrt{2/\pi}\exp\!\left(\frac{\pi(n^2+1)}{2|z|}\right).
\]
Indeed the normalized factor \(v=\sqrt z\,e^{\mp iz}H_n^{(1,2)}(z)\) obeys \(v''\pm 2iv'=(n^2-1/4)v/z^2\). Integrate backwards along the horizontal ray \(z+s\). The fixed-order Hankel expansion gives a limit of modulus \(\sqrt{2/\pi}\) and \(v'\to0\). The Volterra kernel for the left side has modulus \(|1-e^{\pm2is}|/2\le1\). Iteration gives the exponential majorant with exponent \(|n^2-1/4|\int_0^\infty |z+s|^{-2}\,ds\). Writing \(z=|z|e^{i\beta}\) gives the integral \(|z|^{-1}\beta/\sin\beta\le\pi/(2|z|)\), with its limiting value at \(\beta=0\). The Volterra iteration is justified by boundedness on the fixed horizontal ray and factorial decay of the ordered iterated integrals. [Hankel and derivative expansions](https://dlmf.nist.gov/10.17)

Bound orders through \(t\) by this estimate. For the higher orders use the three-term Hankel recurrence. If \(B_n\) majorizes the maximum of the two preceding adjacent normalized Hankel moduli at orders \(n,n-1\), one can use \(B_{n+1}=(1+2n/|z|)B_n\). Including the factorial majorant gives successive ratios at most \(c/(t+1)+2c/|z|<1/2\) on \(\Re z\ge a\). Summation and Cauchy–Schwarz on the low coefficients establish absolute local convergence and
\[
 |h(z)|\le 1+\frac{C m^2}{|z|}\exp(Cm^2/|z|)\qquad(\Re z\ge a).
\]
The bound continues to hold with different absolute constants on \(\Re z\ge a/2\), so there is no finite boundary-value issue at \(\Re z=a\).

Take \(T=2G\), \(s=T-a\), so \(s\asymp G\asymp m^2\) and \(|h(T)|\ge3/4\). Map the half-plane \(\Re z>a\) to the disk by \((z-T)/(z+T-2a)\). Jensen's formula bounds the sum of the Green functions of its zeros at \(T\) by the Poisson boundary mean of \(\log^+|h|\) minus \(\log|h(T)|\). For each fixed \(m\), \(h\) is bounded in the half-plane, so this follows by applying the disk formula at radius tending to one and using dominated convergence on the positive part, including the single exceptional point at infinity. On the boundary
\[
 \log^+|h(a+iy)|\le C\log(2+m)+\frac{C m^2}{\sqrt{a^2+y^2}}.
\]
The mean of the second term with density \(s/[\pi(s^2+y^2)]\) is \(O(\log(2+m))\). Split at \(|y|=s\) and use \(\int_0^s (a^2+y^2)^{-1/2}dy=\operatorname{arsinh}(s/a)\). The tail costs \(O(m^2/s)\). A real zero \(2a\le r\le G\) costs
\[
 \log\frac{1+(r-a)/s}{1-(r-a)/s}\ge 2(r-a)/s\ge r/s.
\]
Therefore, uniformly in the ray angle,
\[
 \sum_{2a\le r\le G:\ U(r,\theta)=0}r\le C G\log(2+m).                 \tag{1}
\]
Here distinct pressure zeros suffice. The same bound counts all radial zeros of \(|w|^2-1\), including multiplicities.

## Converting radial weights to a chamber count

Use the dyadic circles \(r_j=2^{j+1}a\) up to \(G\). On any such circle there are \(O(r_j)\) zeros of \(U\). To see this, orthogonality and the real-axis bounds from the uniform expansion give angular mean \(|w|^2\le [S^2+(1+S)^2]/r_j<1/4\), so \(|U|\ge1/2\) at some real angle \(\theta_0\). The trace in the complex angular disk \(|\theta-\theta_0|\le 2\pi\) has modulus at most \(\exp(Cr_j)\). The incident factor costs at most \(\exp(r_j\sinh(2\pi))\). Each low scattered order costs at most \(e^{2\pi m}/\sqrt{r_j}\) times its coefficient, and the weighted high tail is geometric even after the factor \(e^{2\pi n}\), since \(e^{2\pi}(c/(t+1)+2c/r_j)<1/2\). Jensen in that angular disk bounds the zeros on the interval \([\theta_0-\pi,\theta_0+\pi]\) by \(Cr_j\). Thus at most \(1+Cr_j\) distinct nonzero chambers meet that circle. Summing over the dyadic radii costs \(O(G)\). Chambers completely inside the first circle cost \(O(a^2)\) by their disjointness and the universal Faber–Krahn lower area bound.

Every remaining bounded chamber \(C\) is confined to one shell \(R\le r\le 2R\) with \(R\ge2a\). Let \(I_C\) be its angular projection, a connected arc or the whole circle. Then \(R|I_C|\ge\pi/2\). Indeed the chamber restriction of \(U\) is a nonzero Dirichlet eigenfunction of eigenvalue one. If the angular projection is proper, extend this eigenfunction by zero within the shell and apply the one-dimensional Dirichlet Poincaré inequality on \(I_C\), at almost every radius. The angular part of the energy is at least \((\pi/(2R|I_C|))^2\) times the mass. This argument also covers an arc missing just one angle by approximating the Dirichlet eigenfunction in \(H^1_0(C)\) by compactly supported smooth functions. A full-circle projection already satisfies the width bound. [Dirichlet chamber restriction](../../finite_list_short.tex)

For each \(\theta\in I_C\) the ray meets \(C\) in an open interval whose outer endpoint is a zero of \(U\) at radius at least \(R\). The shell is outside all native material, the chamber is bounded, and radial zeros are isolated by (1) and \(h(T)\ne0\). Different chambers on the ray have distinct outer endpoints, since a one-sided radial interval immediately below that endpoint belongs to only one chamber. For any finite collection of the single-shell chambers, sum \(R\mathbf1_{I_C}(\theta)\) using (1), then integrate in \(\theta\). Each chamber costs at least \(\pi/2\) and the total is \(O(G\log(2+m))\). Together with the preceding two classes this proves the stated bound on \(b(D)\).

A matching \(K\supset D\) has connected exterior contained in the native exterior, so its field agrees with the native field throughout the exterior of \(K\). Each native nonzero chamber lies either in the exterior or in the interior of \(K\), since any boundary point of \(K\) in the native fluid has zero native field. The common unbounded chamber is always fluid. Two distinct regular-closed candidates containing \(D\) differ on some open ball in the native fluid, which contains a native nonzero point. Thus their material choices on the bounded chambers distinguish them. A strict inclusion chain above \(D\) has at most \(b(D)+1\) members. For an unrestricted rival, its fluid outside the native disk can have components separated from the common unbounded joint exterior. Counting zeros of the native continuation on rays controls the native chamber count, and further work would be required to bound all such alternate continuations by the same quantity.

## All connected candidates, including unordered ones

For every native solid \(D\), the number of connected matching candidates \(K\) with \(K\not\subset D\) is at most \(b(D)\). The ordinary count of all connected candidates, allowing \(D\) itself to be disconnected, therefore satisfies
\[
                         L_c\le b(D)+O(A^2)\le C A^4\log(2+A).
\]
Keep the actual native \(D\) as a permanent member of every collective exterior. For a finite family \(S\) of connected candidates, let \(O\) be the unbounded component outside \(D\) and all of \(S\). The native field agrees there with the field of every remaining candidate. At each frontier point in \(E_D\) at least one remaining candidate has a soft wall, so the native field vanishes there by approach from \(O\).

If a member protrudes from \(D\), regular closure gives a material ball outside \(D\). A path in the connected open set \(E_D\) from the far exterior to this ball meets \(\partial O\) in \(E_D\). In a neighborhood missing \(D\), the finite closed wall cover of the frontier gives an open frontier patch on which the owners contain the whole local frontier and the nonowners are absent. The owners share a whole connected material component by shared-wall continuation. Each owner is a connected solid, so the owner is unique. [Shared-wall and patch lemmas](../../finite_list_short.tex)

Delete the owner. The enlarged common exterior \(O'\) contains a ball just inside its old wall patch and still in \(E_D\). A native nonzero point in the ball belongs to a full native chamber lying entirely in \(O'\setminus\overline O\), since its paths cannot cross either frontier inside \(E_D\). The outside of a large ball belongs to \(O\), making this chamber bounded. If the last candidate is deleted, take \(O'=E_D\). Different steps charge distinct native chambers and the deleted owner protrudes from \(D\) at its patch. Continue until all survivors are contained in \(D\). This proves the claimed count of protruding connected candidates.

Apply the usual connected-candidate deletion to the survivors without the permanent \(D\). One full chamber of a single terminal candidate is charged per deletion except the last. Each charged chamber lies inside the native enclosing disk, since all collective exteriors contain its outside. The disjoint chambers each have area at least \(2\pi j_{0,1}^2\) in the scaled coordinates. In fact every charged chamber lies inside \(D\), since the connected \(E_D\) belongs to every collective exterior. Thus \(L_c\le b(D)+1+k^2|D|/(2\pi j_{0,1}^2)\) in physical units. Connectedness is needed when a shared material component identifies an entire owner.

## Rivals with connected joint exterior

Let \(L_{\rm joint}(D)\) count all matching \(K\) for which \(E_D\cap E_K\) is connected. Their individual material component counts are unrestricted. Then
\[
       \log_2 L_{\rm joint}(D)\le b(D)+\frac{k^2|D|}{2\pi j_{0,1}^2}.
\]
This class includes both orders of nested solids and disjoint solids. For disjoint planar solids with connected exteriors the union has connected exterior, as one sees by detouring paths around their finitely many disjoint material components in disjoint exterior collars.

The joint-exterior condition implies equality with the native field at every joint fluid point. By continuity the native field vanishes on \(\partial K\cap E_D\). Assign a bit to each bounded native nonzero chamber indicating whether it is material or fluid for \(K\); the unbounded chamber is always fluid. These bits determine the entire relative material set \(K\cap E_D\), since native nonzero points are dense and \(K\) is regular closed. Indeed distinct relative materials would differ on an open ball in \(E_D\). There are at most \(2^{b(D)}\) possible patterns.

Fix one pattern and a finite family \(S\) realizing it. Outside \(D\) both the relative material and the relative open fluid are identical for every member. This fluid is connected by the joint-exterior assumption and contains the far exterior. Therefore it lies in every nonempty subfamily's unbounded collective exterior. The regions gained when collective exteriors grow in the comparison tree are contained in \(D\), since outside \(D\) a point is either in this common fluid or belongs to the identical material.

In a step where the collective exterior stays fixed, the usual proof locks a whole material component \(B\) that appears in the owner child and is absent as a whole from a nonowner. This component must lie in \(D\). Indeed if it protrudes, there is an interior point of \(B\) in \(E_D\). Join it to infinity in \(E_D\) to obtain a point of \(\partial B\) in \(E_D\). In a sufficiently small ball there the owner has a smooth wall patch and a free exterior collar. Every member has the identical material in that ball. The fluid side is accessible to all members through their common connected fluid outside \(D\). Shared-wall continuation then forces the whole material component \(B\) in every member, contradicting the nonowner at the split. Hence the chamber obtained by replacing \(B\) in a fixed-exterior step is also contained in \(D\).

Along a completed path the growing-exterior and replacement arguments now give one matching field carrying distinct chambers **all inside \(D\)**, one chamber per edge. Their area cost bounds that path length by \(k^2|D|/(2\pi j_{0,1}^2)\). The binary tree bound within each pattern, followed by the count of patterns, proves the claim. The residual unrestricted case consists of rivals whose union with the native solid separates at least one bounded joint-fluid pocket from infinity. [Comparison tree including replacement steps](../../finite_list_short.tex)
