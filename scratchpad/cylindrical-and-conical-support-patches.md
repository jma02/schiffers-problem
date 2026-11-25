# Cylindrical and conical wall patches at every frequency

Let \(D,K\) be compact sound-soft obstacles in \(\mathbb R^n\), \(n\ge3\), with \(C^1\) boundaries and connected exteriors. Suppose an open patch of \(\partial D\) is exposed to the unbounded common exterior and coincides with a patch of the side \(\Sigma\) of one of the following open sets \(C\), in rigid coordinates.

- An infinite straight cylinder \(C=B\times\mathbb R\), where \(B\subset\mathbb R^{n-1}\) is a bounded domain with connected embedded real-analytic boundary. Its side is \(\Sigma=\partial B\times\mathbb R\).
- A solid cone \(C=\{r\theta:r>0,\ \theta\in V\}\), where \(V\) is a domain in \(S^{n-1}\) with connected embedded real-analytic boundary and \(S^{n-1}\setminus\overline V\) contains an open cap. Its regular side is \(\Sigma=\{r\theta:r>0,\ \theta\in\partial V\}\).

If \(K\Subset C\), then for every \(k>0\) and every nonzero finite coherent sum of traveling plane waves
\[
 P(x)=\sum_{j=1}^N c_j e^{ik d_j\cdot x},\qquad d_j\in S^{n-1},
\]
the full far fields of \(D\) and \(K\) for this single incidence differ. There is no diameter restriction. The remainder of \(D\) may extend across the side.

## The trace along a ruling

Suppose the far fields agree. Rellich uniqueness identifies the two total fields in the unbounded common exterior. Exposure and the Dirichlet condition on \(D\) give \(P+w=0\) on the patch, where \(w\) is the outgoing scattered field of \(K\). This field is analytic across every regular side point because \(K\Subset C\). Its total field thus has zero restriction to the whole connected real-analytic side.

Along each ruling \(x=b+t v\), \(t>0\), outgoing decay gives \(P(b+t v)=-w(b+t v)\to0\) as \(t\to\infty\). Take \(b\) at height zero for a cylinder, or at the vertex for a cone. Grouping coincident projected frequencies yields \(F(t)=\sum_\lambda a_\lambda e^{i\lambda t}\) with distinct real \(\lambda\). Since \(F(t)\to0\),
\[
 0=\lim_{T\to\infty}\frac1T\int_0^T |F(t)|^2\,dt
   =\sum_\lambda |a_\lambda|^2 .
\]
Thus \(F\) vanishes for every real \(t\). Varying the ruling gives \(P=w=0\) on \(\Sigma\). For a single traveling wave, its constant nonzero modulus already contradicts decay on the first ruling.

## Flux outside the cylinder or cone

Apply the imaginary part of Green's identity to \(w\) in \(B_R\setminus\overline C\), taking the center on the cylinder axis or at the cone vertex. The side contributes zero because \(w=0\) there. In the cone case first remove \(B_\epsilon\). The inner spherical flux is \(O(\epsilon^{n-1})\) because \(w\) and its gradient are bounded near the vertex. Consequently, for large \(R\),
\[
  \operatorname{Im}\int_{\partial B_R\setminus\overline C}
         \overline w\,\partial_r w\,dS=0 .
\]
Write \(E_R=\{\theta:R\theta\notin\overline C\}\) in these coordinates. The uniform outgoing expansion gives \(w(R\theta)=e^{ikR}R^{-(n-1)/2}(A(\theta)+O(R^{-1}))\), with the corresponding leading factor \(ik\) for \(\partial_r w\). Thus \(k\int_{E_R}|A|^2\,d\theta=O(R^{-1})\). For the cylinder, all sufficiently large \(R\) give \(E_R\) containing a fixed cap separated from both axial directions, by boundedness of \(B\). For the cone take a cap in \(S^{n-1}\setminus\overline V\). Hence \(A\) vanishes on that cap and, by real analyticity, on the sphere. Analyticity in any dimension also follows from Green representation on a fixed enclosing sphere, whose far-field kernel is a plane wave. Rellich uniqueness now makes both scattered fields zero in their respective exteriors. In particular \(P=0\) on the compact wall component \(M\) of \(D\) containing the patch. [Far-field analyticity and Rellich uniqueness](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress-2009.pdf)

## A compact zero wall cannot follow the regular side

Consider the locus in \(\Sigma\) where \(M\) coincides locally with \(\Sigma\). It is nonempty and open. At any limit point in \(\Sigma\), compactness gives membership in \(M\) and continuity gives equal tangents. In a common graph chart write \(x_n=g(x')\) for the analytic side and \(x_n=f(x')\) for the \(C^1\) wall. The analytic identity \(P(x',g(x'))=0\) gives the factorization \(P=(x_n-g(x'))Q\) with \(Q\) analytic, by Taylor expansion in \(x_n-g(x')\).

If the limit point lacked a coincidence neighborhood, points outside \(L=\overline{\operatorname{int}\{f=g\}}\) would approach it in the chart base. Choose one such point \(z\) so close that the closed ball of radius \(\operatorname{dist}(z,L)\) stays in the chart, and let \(a\in L\) be a nearest point. On the open ball \(f\ne g\) on a dense set. The factorization and \(P|_M=0\) give \(Q(x',f(x'))=0\) throughout the ball. At \(a\), \(f=g\) and \(Df=Dg\).

In coordinates translated by \((a,g(a))\), let \(H_m\) be the first nonzero homogeneous term of \(P\). It is harmonic by the Helmholtz equation. Put \(\ell(y)=y_n-Dg(a)y'\). The factorization gives \(H_m=\ell Q_{m-1}\), where \(Q_{m-1}\) is the first homogeneous term of \(Q\). For every \(v\cdot(z-a)>0\), insert \(x'=a+tv\) in the graph identity for \(Q\), divide by \(t^{m-1}\), and send \(t\downarrow0\). This gives \(Q_{m-1}(v,Dg(a)v)=0\). Polynomial identity extends this equality to the whole tangent plane \(\ell=0\). Thus \(H_m\) has zero value and normal derivative there. The harmonic equation recursively forces every normal Taylor coefficient to vanish, contradicting \(H_m\ne0\).

The coincidence locus is therefore also closed in \(\Sigma\). Connectedness puts the entire unbounded regular side in compact \(M\), which is impossible. Taking limits within \(\Sigma\) keeps the cone vertex outside every graph argument. [Planar supporting patches and tangent-ball continuation](high-multiplicity-smooth-membranes-with-a-common-wall-arc.md)
