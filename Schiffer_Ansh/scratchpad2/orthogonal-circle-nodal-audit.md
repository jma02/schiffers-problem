# Orthogonal nodal arcs obstructed by a conformal second derivative

Let \(v\) be a nonzero analytic solution of \(\Delta v+k^2 H(x,y)v=0\) near the origin, \(k>0\), with zero trace on the two perpendicular coordinate axes. It suffices to have zero trace on one ray of each axis, by analyticity at the origin. The necessary condition is
\[
                                   H_{xy}(0)=0.
\]
The calculation works at arbitrarily high finite vanishing order and for a complex solution by taking a nontrivial real projection when \(H\) is real.

Write \(P_j\) for the homogeneous term of degree \(j\) in \(v\) and \(H_j\) for that in \(H\). If \(n\) is the first nonzero degree, \(P_n=c r^n\sin(n\theta)\), with \(c\ne0\) and even \(n\ge2\). Indeed \(P_n\) is harmonic, and the two zero axes give these restrictions. Each \(P_j\) vanishes on the axes separately. The next term \(P_{n+1}\) is harmonic and vanishes, since its degree is odd. The angular profile of \(P_{n+2}\) is a combination of \(\sin(n\theta)\) and \(\sin((n+2)\theta)\): its forcing is proportional to \(H_0P_n\), and the two endpoint conditions remove the cosine harmonic term.

At degree \(n+2\) in the equation for \(\Delta P_{n+4}\), the source is \(-k^2(H_0P_{n+2}+H_1P_{n+1}+H_2P_n)\). The angular operator on \(P_{n+4}(1,\theta)\) is \(\partial_\theta^2+(n+4)^2\). Its projection against \(\sin((n+4)\theta)\) on \([0,\pi/2]\) is zero, by two integrations by parts and Dirichlet values at both endpoints. The \(H_0,H_1\) terms above therefore do not contribute. The diagonal terms of \(H_2\) are a linear combination of \(1,\cos2\theta\) on the unit circle, producing only lower even sine frequencies when multiplied by \(\sin(n\theta)\). The mixed coefficient contributes \((H_{xy}(0)/2)\sin2\theta\). Its integral multiplier is
\[
 \int_0^{\pi/2}\sin((n+4)\theta)\sin(n\theta)\sin(2\theta)\,d\theta
   =\frac12\left(-\frac13+\frac1{(n+2)^2-1}\right)
   =-\frac{n(n+4)}{6(n+1)(n+3)}\ne0 .
\]
This proves the condition. No higher Taylor data are needed.

For a local conformal map \(z=F(s)\) with \(F'(0)\ne0\), \(H=|F'|^2\) gives \(H_{xy}(0)=-2\operatorname{Im}(F'''(0)\overline{F'(0)})\). With \(L=F''/F'\), the signed curvatures of the oriented arcs \(x\mapsto F(x)\) and \(y\mapsto F(iy)\) are \(\kappa_1=\operatorname{Im}L/|F'|\), \(\kappa_2=\operatorname{Re}L/|F'|\) at the crossing. Differentiation along the arclength of the first arc gives
\[
                 \kappa'_1+3\kappa_1\kappa_2
                    = \operatorname{Im}(F'''/F')/|F'|^2 .
\]
Thus two arcs which can be straightened simultaneously by a conformal map must satisfy \(\kappa'_1+3\kappa_1\kappa_2=0\) to be simultaneous Helmholtz zeros. This excludes, in particular, two orthogonally intersecting genuine circles: a Möbius transformation sending their other intersection to infinity straightens both, whereas their curvatures are nonzero and constant. A straight radial nodal line and a nodal circle about the same center satisfy the identity, consistent with separated Bessel modes.

## The power oval and its invariant circle

Let \(f(t)=c+a[(b+t)^m-b^m]\), \(a\ne0,\ b>m\ge2\), in the established embedded power-oval family. Write \(R=\sqrt{b^2-1}\), \(p=(-1+iR)/b\), and put \(t=(p-s)/(1-ps)\) for \(s=x+iy\). At \(s=0\) the two curves \(|t|=1\) and \(|b+t|=R\) cross. The former becomes \(\operatorname{Im}s=0\), from \(|p-s|=|1-ps|\), and the latter becomes \(\operatorname{Re}s=0\), since
\[
 b+t=(b+p)\frac{1+\bar p s}{1-ps},\qquad |b+p|=R,\qquad p+\bar p=-2/b.
\]
The coordinate is regular there, with \(p^2\ne1\) and \(b+p\ne0\).

For the pullback of a physical Helmholtz field the coefficient is \(H=|(f\circ t)'|^2\), with
\[
             (f\circ t)'=C(1+\bar p s)^{m-1}(1-ps)^{-(m+1)},\qquad C\ne0.
\]
If the holomorphic factor after \(C\) has quadratic coefficient \(B\), then \(H_{xy}(0)=-4|C|^2\operatorname{Im}B\). The term from the squared linear coefficient is radial. Direct binomial multiplication gives
\[
 \operatorname{Im}B
   =\left[\binom{m+2}{2}-\binom{m-1}{2}\right]\operatorname{Im}(p^2)
   =3m\operatorname{Im}(p^2).
\]
Consequently \(H_{xy}(0)=24m|C|^2 R/b^2\ne0\), contradicting the necessary condition. An analytic Dirichlet eigenfunction extends across the regular analytic boundary locally. Its zero trace on the ordinary rim and on the interior invariant-circle arc would give the prohibited two rays. This reasoning uses the curved *physical* images of the axes; no metric symmetry of these curves has been assumed.

Within the unit parameter disk the locus \(|b+t|=R\) is one connected circular arc, joining \(p\) to \(\bar p\). It is exactly the inverse image there of the physical circle \(|z-(c-a b^m)|=|a|R^m\). Hence an eigenfunction cannot vanish at distinct physical points of that arc accumulating in the interior; otherwise analyticity makes it vanish on the whole arc up to the crossing. The same conclusion follows from accumulation at a regular endpoint if there is an analytic extension across it. Thus an infinite set of distinct physical limit marks on that arc is an eigenfunction uniqueness set in this precise sense. In the two-generator case a finite set of limit marks cannot be substituted for the arc by this argument alone. [Power-oval reflection geometry](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/power-oval-all-limit-interiors.md)

**What worked.** The first possible mixed quadratic term produces an angular solvability condition at degree \(n+4\); all terms involving the unspecified lower Taylor coefficients lie in other sine modes. The explicit conformal factor violates this condition for the entire power-oval family.

**Where it stops.** Orthogonality alone is compatible with simultaneous nodal arcs, as separated Helmholtz solutions on straight axes show. The argument uses the nonzero mixed derivative computed above, and an application to scattered fields or rivals still needs separate evidence forcing the relevant zero trace or eigenfunction.
