# Analytic interfaces and polar remainders at a first crossing

Fix an attainable sound-soft far field for one traveling plane wave at \(k>0\) in \(\mathbb R^n\), \(n\ge2\). Let \(C=\mathcal A_F\) be the exterior nonzero chamber with measured field \(U_\infty\). Take a regular first crossing and continue its inner germ along all paths of nonzero values. Suppose this gives a single-valued field \(V\) on a bounded chamber \(A\subset\operatorname{int}H_F\), with \(V\in H^1_0(A)\). Set

\[
 E=\operatorname{int}\overline{C\cup A},\qquad
 K=E\setminus(C\cup A),\qquad
 T=\mathbf1_C U_\infty+\mathbf1_A V,\qquad L=\Delta+k^2.
\]

The two chambers are connected and disjoint. Their union is dense in \(E\), and the entrance ball joins them there. The first-crossing theorem identifies \(LT=0\) in \(E\) as the exact condition for this pair of fields to realize the datum on \(E\). Its complementary solid then gives a second variational realization alongside the canonical solid with exterior \(\operatorname{int}\overline C\). [First-crossing theorem in the manuscript](../finite-list/finite_list.tex)

## One local comparison per analytic interface

Let \(\Sigma\) consist of the points of \(K\) at which \(K\) is locally an embedded real-analytic hypersurface. Set \(P=K\setminus\Sigma\), a relatively closed subset of \(E\). Each point of \(\Sigma\) has a small chart cut into two connected sides by \(K\). Each side belongs to one of \(C,A\), and both sides can belong to the same chamber. Write \(T_\pm\) for the fields on these two sides and \(\nu_\pm\) for their respective outward unit normals.

**Criterion.** The identity \(LT=0\) in \(E\) holds if and only if both of the following conditions hold.

1. \(P\) has locally zero \(H^1\) capacity in \(E\).
2. On one nonempty relatively open patch of each connected component of \(\Sigma\),
   \[
       \partial_{\nu_+}T_+ + \partial_{\nu_-}T_-=0 .
   \]

The chosen entrance supplies condition 2 on its component. On a component having \(C\) on both sides, the condition also holds automatically. A chart of this type lies in \(\operatorname{int}\overline C\), where the zero-extended exterior field already solves Helmholtz.

**Necessity.** Elliptic regularity gives an analytic representative \(t\) of \(T\). It agrees pointwise with the chosen field in each chamber. In fact \(K=Z(t)\) pointwise. If \(t(p)\ne0\), take a ball \(B\subset E\) about \(p\) on which \(t\ne0\). Density gives \(y\in B\cap(C\cup A)\). Continuing the germ at \(y\) along the segment to \(p\) inside \(B\) puts \(p\) in that same chamber, by maximal continuation along nonzero paths. This step includes possible punctures that a Sobolev representative alone would miss.

The zero set of the real-analytic function \(|t|^2\) has empty interior. A locally finite analytic stratification of that set has dimension at most \(n-1\). Its strata of dimension \(n-1\) lie in \(\Sigma\) by the frontier condition. Hence \(P\) lies in a countable union of smooth pieces of codimension at least two. Each such piece has zero local \(H^1\) capacity. In local normal coordinates a logarithmic cutoff about a compact chart of codimension two has energy tending to zero, and the same cutoff works in higher codimension. Countable subadditivity gives condition 1. The common analytic field gives condition 2 with the opposite outward normals. [Bierstone and Milman, Corollary 2.11](https://www.numdam.org/item/10.1007/BF02699126.pdf)

**Sufficiency.** The two zero extensions belong locally to \(H^1\), and their one-sided traces vanish on every analytic chart of \(\Sigma\). This follows from the chamber \(H^1_0\) condition, localized by cutoffs for \(C\). It holds even when the same chamber occupies both sides of a slit. On either side analytic Dirichlet regularity extends the field analytically across the chart. Integration by parts there gives

\[
 LT=-\bigl(\partial_{\nu_+}T_+ + \partial_{\nu_-}T_-\bigr)
            \,\mathcal H^{n-1}\!\restriction\Sigma .
\]

The density is real analytic in surface coordinates. Its definition is invariant under interchanging the two sides, including along a component with no global choice of normal. The analytic identity theorem extends the cancellation from the specified patch to its entire component. Now \(LT\in H^{-1}_{\mathrm{loc}}(E)\) is supported in \(P\). On each relatively compact test region, smooth tests avoiding a relatively closed polar set are dense in \(H^1_0\). Continuity gives \(LT=0\). [Morrey, *Multiple Integrals in the Calculus of Variations*, Theorem 5.7.1′](https://www.math.sci.hokudai.ac.jp/~jimbo/morrey.pdf) · [Morrey and Nirenberg, analytic elliptic regularity](https://doi.org/10.1002/cpa.3160100204)

In particular, a nonpolar \(P\) is a geometric obstruction for every choice of the field on the same spatial chamber. If any realization contains that bounded chamber, its regular-open exterior contains \(E\). Its field on \(E\) has exactly \(C\) and \(A\) as its nonzero set there, by density and maximality of the native chambers. Thus adding further chambers elsewhere preserves this geometric obstruction. For a fixed proposed field, a nonzero conormal sum at one point is already a certificate of failure. On a component where it fails, the sum is nonzero at surface-almost every point.

## When a single entrance settles the comparison

Suppose the entire \(K\) is a connected embedded \(C^\infty\) hypersurface in \(E\). **The proposed \(T\) realizes the datum exactly when \(K\) is real analytic at every point.** If \(T\) realizes the datum, the equality \(K=Z(t)\) and Malgrange's theorem make each smooth hypersurface germ analytic. If \(K\) is analytic, the entrance supplies cancellation on the sole component and \(P\) is empty. More generally, a single nonanalytic \(C^\infty\) hypersurface germ contained in \(K\) excludes the spatial chamber. Any analytic zero set containing that germ and having empty interior would have the same dimension as the germ. [Malgrange, *Ideals of Differentiable Functions*, Chapter VI, Proposition 3.11](https://mathweb.tifr.res.in/Documents/Publications/Studies/SM_03-Ideals-of-Differentiable-Functions.pdf#page=106)

A separating hypersurface also gives a criterion with fewer assumptions on the rest of \(K\). Suppose \(A=\operatorname{int}\overline A\) and \(K\) contains a connected embedded real-analytic hypersurface \(M\) through the entrance, relatively closed in \(E\) and separating \(C\) from \(A\) in \(E\). This separation is automatic for a compact connected embedded hypersurface without boundary through the entrance, by Jordan–Brouwer separation. Then \(T\) realizes the datum. Indeed every component of \(E\setminus M\) meets the dense union \(C\cup A\), so there are exactly two. Each point on \(A\)'s side lies in \(\operatorname{int}\overline A=A\). Each point on \(C\)'s side lies in \(\operatorname{int}\overline C\), where \(T\) already solves Helmholtz. The two side fields have zero trace on \(M\) by their chamber extensions. Analyticity propagates their conormal agreement from the entrance throughout \(M\).

## How topology counts the remaining components

Put \(Y=E\setminus P\), and use singular homology over \(\mathbb F_2\). Write \(\mathscr M=\pi_0(\Sigma)\), with \(M_0\) the entrance component. There is an exact count

\[
 \dim_{\mathbb F_2}
 \frac{H_1(Y)}{\operatorname{im}H_1(C)+\operatorname{im}H_1(A)}
       =\#(\mathscr M\setminus\{M_0\}) .
\]

Indeed, \(\Sigma\) is a closed embedded hypersurface of \(Y\) and \(Y\setminus\Sigma=C\sqcup A\). Excision in a tubular neighborhood and the mod-two Thom isomorphism give

\[
 H_1(Y,Y\setminus\Sigma)\simeq H_0(\Sigma)
     =\bigoplus_{M\in\mathscr M}\mathbb F_2 e_M .
\]

A short transverse arc represents \(e_M\). In the long exact sequence of the pair its boundary is \([C]+[A]\) when the two sides belong to different chambers, and zero when they belong to the same chamber. The entrance has nonzero boundary. A basis of the kernel has one element for each \(M\ne M_0\), namely \(e_M+e_{M_0}\) in the first case and \(e_M\) in the second. Exactness identifies this kernel with the displayed quotient. The argument includes infinitely many components because each homology chain uses finitely many simplices. Mod-two coefficients include one-sided hypersurface components. [Goresky and Hingston, Appendix B.1, homological Thom isomorphism](https://www.math.ias.edu/~goresky/pdf/loops4a.pdf)

There are consequently at most \(b_1(Y;\mathbb F_2)\) additional components. If \(P\) is locally polar and the two chambers carry generators of \(H_1(Y;\mathbb F_2)\), the entrance forces exact gluing. Connectedness of \(C,A,E\) alone leaves room for several distinct interfaces or a slit with the same chamber on both sides. Removing \(P\) can create homology even when \(P\) is polar, as a puncture in a planar disk illustrates. The comparison concerns the exact datum and the indicated retained chamber.
