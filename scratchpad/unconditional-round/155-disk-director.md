# The incident axis forces two singular current directions on a disk

Let the sound-soft obstacle be the closed disk with center \(c\) and radius \(a>0\). Illuminate it with the plane \(e^{ikd\cdot x}\), at any \(k>0\) and any unit direction \(d\). Write \(J=\Im(\overline U\nabla U)\) for the native current. The far-field germ of its unoriented direction has **no continuous projective extension through either \(c+ad\) or \(c-ad\)** that agrees with the native direction at nonzero fluid currents. Thus every finite marked set for the single-valued analytic director of [152](152-levels.md) contains both points. This assertion includes frequencies at which the complex conormal might vanish at an endpoint.

Translate and rotate the disk to put \(c=0,d=(1,0)\). The constant change in incident phase leaves \(J\) unchanged. Reflection in the incident axis preserves the incident wave, the obstacle and the radiation condition, so \(U(x,-y)=U(x,y)\). On the two open exterior axial rays \(J\) is horizontal. Each ray has points with nonzero current arbitrarily close to its wall endpoint because \(J_x\) is real analytic on that ray and tends to \(k\) at its infinite end.

The other limiting direction comes from the wall side. Put \(s=r-a\), \(q(\theta)=\partial_r U(a,\theta)\) and \(A(\theta)=\Im(\bar q q')\), where the prime is angular differentiation. Analytic boundary regularity and the polar Helmholtz equation give
\[
 U=s q-\frac{s^2}{2a}q+O(s^3),\qquad
 J_\theta=\frac{s^2}{a}A+O(s^3),\qquad
 J_r=-\frac{s^3}{3a^2}A'+O(s^4).
\]
Here \(J_\theta\) denotes the component along the *unit* polar tangent. The last identity follows by integrating \(\partial_r(rJ_r)=-\partial_\theta J_\theta\) from the rim. The angular derivatives of the Taylor remainders obey the same estimates. The real analytic function \(A\) cannot vanish on an interval. Otherwise, on a subinterval where \(q\ne0\), the conormal has constant phase. One real quadrature then has zero Cauchy data there, hence vanishes in the connected native exterior, contrary to its nonzero incident standing wave and decaying scattered part. The same argument precludes \(q=0\) on an interval. Consequently points of the rim with \(A\ne0\) approach either pole. Along each associated outward radial approach the current direction tends to the rim tangent. A diagonal sequence therefore gives the vertical line at either pole, while the axial sequence gives the horizontal line. These are distinct points of \(\mathbb{RP}^1\). For a putative far-germ director on a finitely punctured plane, collinearity with \(J\) continues throughout the connected punctured exterior, so these sequences apply to that director.

The two-point conclusion also holds for each individually invariant component of a planar \(C^2\) sound-soft obstacle symmetric about an incident axis. At every axial wall point reflection fixes the outward normal and hence the wall tangent is perpendicular to the axis. There is a local axial fluid interval there. If \(J_x\) vanished on that interval, either \(U\) vanished there or it had constant phase on a subinterval. Reflection gives zero transverse derivative as well, forcing the corresponding nonzero incident quadrature to vanish by Cauchy uniqueness. An analytic director regular at the wall point must be tangent there by the transport argument of [152](152-levels.md), in conflict with those axial currents. An invariant connected material interior meets the axis, by joining an interior point to its reflection. The bounded open slice containing that intersection has two distinct wall endpoints. This argument for \(C^2\) walls uses differentiability of the proposed director. The disk limit above applies already to continuous directors.

## A numerical benchmark at both poles

With \(k=1,a=0.45\), the disk series and the Bessel Wronskian give
\[
 q(\theta)=-\frac{2i}{\pi a}\sum_{m\in\mathbb Z}
               \frac{i^m e^{im\theta}}{H_m^{(1)}(ka)} .
\]
At \(\theta=0,\pi\) one has \(q'=0\) by reflection, so \(A'=\Im(\bar q q'')\). Multiplication of the series terms by \(-m^2\) gives \(q''\). The last two columns compare the predicted radial limit with direct evaluation of \(s^{-3}\Im(\bar U\partial_r U)\) at finite clearance, using the incident plane and its outgoing Dirichlet Hankel series.

| Rim point | \(A'\) | Limit of \(s^{-3}J_r\) | At \(s=0.002\) |
| --- | ---: | ---: | ---: |
| \(+ad\), downstream | −1.32349681021 | +2.17859557236 | +2.154576 |
| \(-ad\), upstream | +5.26871139023 | −8.67277595099 | −8.577184 |

Symmetric cutoffs \(|m|\le16\) and \(|m|\le24\) agree at the digits reported for the limits. The values illustrate the current near this disk. The all-frequency proof requires neither \(A'\ne0\) at a pole nor a finite series truncation. [Disk-field conventions and implementation](152-current-check.py)
