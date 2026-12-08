# Scattered gradient energy on both sides of a winding loop

Let \(U=p+w\), \(p(x)=e^{ikd\cdot x}\), be the total field for one prescribed plane wave in the plane. Let \(C\) be a bounded component of the true exterior where \(U\ne0\). Every such chamber contains a smooth simple closed loop \(\gamma\) on which \(U\) has nonzero winding. Orient it counterclockwise, write \(n=\operatorname{wind}_\gamma U\), and take \(0<r<\min_\gamma |U|\). There is no size restriction in the following identity. In the regular-closed generator class, every ambiguity yields a pair differing by the addition of a single bounded chamber closure. [Winding loop in a physical chamber](../winding-on-small-level-contours-and-the-finite-list.md) · [Single-chamber reduction](../one-chamber-nested-reduction.md)

Write \(G=\bar p\,w\) and \(V=\bar p\,U=1+G\) in \(C\). Identify each complex value with its two real coordinates, and set \(j_G=\det DG\) for the real Jacobian with the standard plane orientations. The following two signed measures of the *same scattered field* are determined exactly. For every bounded measurable \(h\) supported in \(0<|z|<r\),
\[
\begin{aligned}
 \int_{C\cap\operatorname{int}\gamma}h(V) j_G\,dx
       &= n\int_{|z|<r}h(z)\,dz,\\
 \int_{C\cap\operatorname{ext}\gamma}h(V) j_G\,dx
       &=-n\int_{|z|<r}h(z)\,dz .
\end{aligned}                                                     \tag{1}
\]
Here the interior and exterior refer to the bounded and unbounded sides of the Jordan loop. At almost every such target \(z\), the number of its positive-orientation preimages minus the number of its negative-orientation preimages is \(n\) on the inside and \(-n\) on the outside. In particular every chamber needs at least \(\pi |n|r^2\) of positive Jacobian and the same amount of negative Jacobian where \(0<|U|<r\). On the inside the sign of \(n\) supplies this charge, and on the outside the opposite sign supplies it.

To prove (1), extend \(U|_C\) by zero on the entire complement of \(C\) and multiply the extension by \(\bar p\). Call the resulting compactly supported \(H^1\) function \(F\); on \(C\) it equals \(V\), while its weak derivative vanishes almost everywhere off \(C\). This extension is zero on any holes as well. For \(C^2\) or \(C^{1,\mathrm{Dini}}\) sound-soft walls it is continuous; the variational proof uses only its Dirichlet energy and smoothness near \(\gamma\). The factor \(\bar p\) has a global phase lift, so \(F|_\gamma\) has winding \(n\) around every point of \(B_r\). For a smooth target test \(h\) take a smooth one-form \(\alpha\) with \(d\alpha=h(z)\,dz_1\wedge dz_2\). On the inside of \(\gamma\), Stokes gives \(\int h(F)\det DF=\int_\gamma F^*\alpha=n\int h\). On the outside use a large circle beyond the support of \(F\); its image is one point, and the inner boundary has the reverse orientation. For \(H^1\) extensions, approximate strongly in \(H^1\), preserving \(F\) on a collar of \(\gamma\) and outside a fixed ball. The determinants converge in \(L^1\), which gives the identity for smooth bounded tests, then equality of measures. The area formula on a compact exhaustion of the smooth interior of \(C\) gives the signed multiplicities. This proof applies even if other chambers or true material occupy part of the Jordan interior. [Dirichlet extension at rough frontiers](312-rough-recovery.md) · [Earlier degree test for the total field in a detached room](../../Schiffer_Ansh/scratchpad/detached-soft-gradient-image.md)

For either side set \(S=C\cap\{\text{that side of }\gamma\}\cap\{0<|U|<r\}\). The directional energies of the scattered field satisfy
\[
  \sqrt{\det\!\int_S (DG)^T DG\,dx}\ \ge\ \pi |n|r^2,\qquad
  \int_S |(\nabla-ikd)w|^2\,dx\ \ge\ 2\pi|n|r^2.                 \tag{2}
\]
Indeed the square root of the determinant is superadditive on positive semidefinite two-by-two matrices. For positive definite \(A\) this follows for \(A+B\) by diagonalizing \(A^{-1/2}BA^{-1/2}\) and applying the arithmetic-geometric mean inequality to its two eigenvalues; approximation treats the singular case and integration. It follows that the left side of (2) is at least \(\int_S |j_G|\), bounded below by (1). The trace is at least twice the square root of the determinant, and \(|DG|^2=|(\nabla-ikd)w|^2\). Thus both sides together require energy at least \(4\pi |n|r^2\), entirely on points where the scattered pressure lies within distance \(r\) of \(-p\). For a prescribed direction \(e\), (2) also bounds below the product of the \(e\) and \(e^\perp\) directional energies after subtracting the square of their real cross integral.

The signs can be checked on the Dirichlet disk mode \(U=J_1(ks)e^{i\theta}\), in polar coordinates \((s,\theta)\) up to the first positive root. Take \(\gamma\) at the positive radial maximum and \(d=(1,0)\). Writing \(R(s)=J_1(ks)\), the gauged determinant is \(RR'(1+ks\sin\theta)/s\). Integrating through \(0<R<r\) on each side of the maximum gives \(+\pi r^2\) and \(-\pi r^2\), respectively, since the angular sine integrates to zero. This checks the degree identity on an eigenmode.

## Accounting for the unobserved disk

Suppose a known disk contains the true obstacle and a smooth concentric reporting circle of radius \(b\) in the true fluid satisfies \(kb<j_{0,1}\). The exterior data determine \(U,\partial_\nu U\) on this circle. An assignment \(I\) specifies which of its nonzero intervals belong to \(C\); the whole circle and the empty assignment are allowed when applicable. Put \(Y=\mathbf1_C U\) with the zero extension just used, \(f=\mathbf1_I U\) on \(\partial B_b\), and let \(H\) be the regular Helmholtz solution with trace \(f\) in the empty disk. Define
\[
 a(h,h)=\int_{B_b}(|\nabla h|^2-k^2|h|^2),\qquad
 \lambda=j_{0,1}^2/b^2,\qquad
 D_I=\Re\int_I\overline U\,\partial_\nu U\,ds-a(H,H).
\]
For the actual assignment \(D_I=a(Y-H,Y-H)\ge0\). The chamber's weak equation gives the outer flux by testing with a radial cutoff tending to the disk indicator; the products \(U\,\partial_\nu\overline U\) on the assigned intervals vanish at their endpoints. The empty-disk lift is form-orthogonal to every zero-trace difference. Since \(\lambda>k^2\), Poincaré on \(Y-H\) gives
\[
 \int_{B_b}|\nabla(\bar pY)|^2\le
 B_I:=\left(\|(\nabla-ikd)H\|_2+
       \frac{\sqrt\lambda+k}{\sqrt{\lambda-k^2}}\sqrt{D_I}\right)^2 .       \tag{3}
\]
In particular the procedure also rules out a negative \(D_I\). Every quantity on the right comes from the measured trace, its derivative and the empty disk. [Reporting-circle trace proof](311-chamber-traces.md)

The *signed* amount of the missing Jacobian is itself observable. Define the target one-form \(\alpha_r(0)=0\) and
\[
 \alpha_r(z)=\tfrac12\min(1,r^2/|z|^2)(z_1\,dz_2-z_2\,dz_1),
 \qquad S_I=\int_{\partial B_b}(\bar p f)^*\alpha_r ,
\]
with the reporting circle oriented counterclockwise. Its bounded exterior derivative is \(\mathbf1_{|z|<r}\,dz_1\wedge dz_2\). Stokes gives
\[
 S_I=\int_{B_b\cap C\cap\{0<|U|<r\}}j_G\,dx .
\]
For instance use smooth radial approximations to the disk indicator and their primitives. The target circle \(|z|=r\) and the origin have zero area, hence their inverse images carry zero Jacobian mass. The boundary traces are piecewise smooth with zero values where the assignment changes. The pointwise bound \(2|\det D(\bar pY)|\le|\nabla(\bar pY)|^2\) and (3) now bound the missing charge of orientation \(\sigma=\pm1\) by \(B_I/4+\sigma S_I/2\).

Let \(X\) be any certified *superset* of \(C\setminus B_b\) in the measured exterior. For instance at \(kR\le2.367\) use the enclosing polygon outside the reporting disk and remove any open subset known to belong to the unbounded nonzero component. Both necessary inequalities are
\[
 \int_{X\cap\{0<|U|<r\}}[\sigma j_G]_+\,dx
                  +\frac{B_I}{4}+\frac{\sigma S_I}{2}
       \ \ge\ \pi |n|r^2,\qquad \sigma=\pm1 .                       \tag{4}
\]
They apply regardless of which part of the winding loop is observed. A bound on the measured part alone cannot account for the missing positive or negative charge. If an entire Jordan side in \(C\) is known to lie outside the reporting disk, (1) and (2) apply directly to that side without the allowance in (3).

At \(kR\le2.367\), take \(b=2.38/k\) and the one-sided \(C^{1,\mathrm{Dini}}\) class with connected exterior. A last rival forces a nonzero-winding loop in a component above a certified positive pressure threshold. Splitting a polygonal approximation of that loop at transverse self-intersections and smoothing a simple cycle of nonzero winding preserves the threshold. Use any common \(r\) below the threshold and \(|n|\ge1\) in (4); if the component's winding subgroup is \(2\mathbb Z\), use \(|n|\ge2\). Rejection for every geometrically possible assignment excludes a second generator. At arbitrary size, a particular witnessed winding loop supplies its own admissible \(r\) in (1) and (2). The exterior budget in (3) requires a subcritical reporting disk. The established size-only uniqueness radius remains \(2.3005\). [Uniform positive-pressure winding](314-superlevel-winding.md) · [Size-only theorem](312-rough-recovery.md)
