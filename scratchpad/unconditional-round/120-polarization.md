# Size and catalogue bounds from the cross section of an exceptional column

Take a sound-soft full column \(F\) of one prescribed unit traveling plane, in the convention \(u^s\sim r^{-(n-1)/2}e^{ikr}F\) with ordinary spherical measure. Suppose it is exceptional: one real quadrature extends entirely. Put
\[
  L_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4},\qquad
  A=\frac{\|F\|_{L^2(S^{n-1})}}{2|L_n|},\qquad B=1+A^2 .
\]
The following constants depend only on dimension. For *every* connected boundary component \(\Sigma\) of *every* smooth generator of this column, the width along the incident direction \(d\) satisfies
\[
 k\operatorname{width}_d(\Sigma)\le C_n D_n(B),\qquad
       D_2(B)=B^2,\quad D_3(B)=B\log(2+B),\quad D_{n\ge4}(B)=B.       \tag{1}
\]
In \(n\ge3\) the same estimate holds for the full diameter, with a changed dimensional constant. In particular an outer wall violating this estimate cannot have a deficient column in the proposed direction, at any frequency.

There is also a uniform bound \(\mathcal L\) for the entire physical list, including disconnected or crossing candidates, with no enclosing region or reference obstacle among its parameters:
\[
 \log_2\mathcal L\ \le \begin{cases}
 C B^5,&n=2,\\
 C_n B\,D_n(B)^n,&n\ge3 .
 \end{cases}                                                         \tag{2}
\]
These are upper bounds; their powers have not been optimized. Earlier support-point tests count marks of each *particular* continued field and give a cross-section lower bound from two glancing points. Here the total cross section alone controls the size of each wall and the number of choices. In the arguments below every compact embedded smooth hypersurface carried by the same continued real phase is eligible. [Entire-phase criterion and earlier support-point counts](../entire-phase-glancing-test.md)

## Evaluations along separated slices

Scale spatial coordinates by \(k\). On the wall one has \(f=0\) for the entire real function
\[
 f(x)=\cos(d\cdot x+\phi)+H_g(x),\qquad
 H_g(x)=\int_{S^{n-1}}g(\theta)e^{i\theta\cdot x}\,dS_\theta,
 \qquad g=e^{i\phi}F/(2L_n),\quad \|g\|_2=A.
\]
This same \(f\) works for every generator by the real-quadrature criterion. Let a glancing point mean a point of a smooth wall whose tangent plane contains \(d\). There \(\partial_d f=0\) even at a critical zero of \(f\). The two scalar equalities combine to give
\[
 \left|H_g+\frac1i\partial_d H_g\right|=1.                           \tag{3}
\]
This is the modulus of a linear evaluation of \(g\) with angular weight \(w(\theta)=1+d\cdot\theta\). At any wall point on a cosine extremum plane \(d\cdot x+\phi\in\pi\mathbb Z\), use instead \(|H_g|=1\) and \(w=1\).

For either weight the evaluation vectors at \(x_i,x_j\) have Gram entries of modulus at most \(C_n(1+|x_i-x_j|)^{-\alpha}\), \(\alpha=(n-1)/2\). These are spherical Fourier transforms of the fixed polynomial weight \(w^2\). The bound follows by stationary phase, or by taking at most two spatial derivatives of the spherical Bessel formula. If \(N\) unit-modulus readings have an ordering with \(|x_i-x_j|\ge |i-j|\), the maximum absolute Gram row sum gives
\[
       N\le C_n A^2\left(1+\sum_{j=1}^N j^{-\alpha}\right).           \tag{4}
\]
This bounds \(N\) by \(C_n D_n(B)\), including the borderline inversion \(N\le C A^2(1+\log N)\) in dimension three. [Spherical Bessel integral](https://dlmf.nist.gov/10.9) · [Large-argument and differentiated bounds](https://dlmf.nist.gov/10.17)

Connectedness of the wall makes its height range an interval. Select a point at every cosine extremum in it to obtain (1). For \(n\ge3\), project the wall onto \(d^\perp\), writing \(P\) for its compact connected image. Every boundary point of \(P\) lifts only to glancing points, because otherwise the projection of the tangent space is invertible and the image is locally open. For any transverse unit \(h\) and any \(t\in h\cdot P\), the fiber \(\{y\in P:h\cdot y=t\}\) contains a boundary point of \(P\): maximize \(e\cdot y\) there for a further unit \(e\perp d,h\). An interior maximizer could move in direction \(e\). Select glancing lifts at unit steps in the interval \(h\cdot P\) and apply (4). All transverse widths and the axial width are thereby bounded, proving the diameter assertion.

## Covering the candidate list

For the weight in (3), choose \(R=C_n B^{1/\alpha}\ge1\) large enough that two evaluations at distance at least \(R\) have Gram entry at most \(1/(2B)\). A collection of \(m\) such mutually separated glancing points satisfies
\[
             m\le A^2(C_n+(m-1)/(2B))\le C_n A^2+m/2 .
\]
Consequently all glancing points of all the walls together can be covered by at most \(C_n B\) balls of radius \(R\) by a greedy separated selection. In fact the same selection can use the data-defined level set (3) on all of space. Every wall has a glancing point, for instance at an extremum of a transverse coordinate.

In \(n\ge3\), enlarge these balls by the diameter bound (1). Each whole wall and the region it encloses lie in one enlarged ball, since the ball is convex. Their total union has volume at most \(C_n B D_n(B)^n\). A material component is the closure of a union of whole bounded nodal domains of \(f\): a nonzero nodal domain cannot cross its boundary, and the nonzero points are dense in its interior. Each such domain has first Dirichlet eigenvalue one and at least the Faber–Krahn volume, by zero extension and level truncation of its one-sign solution. Thus the total number of distinct domains available to the entire list is bounded by the stated volume divided by that dimensional minimum. A candidate is identified by its selected domains, proving (2).

In the plane we count distinct closed wall curves themselves. Every such curve must exit each closed unit square it meets, because its bounded Jordan interior supports the nonzero Dirichlet eigenfunction \(f\) at one, whereas a unit square has first eigenvalue \(2\pi^2\). Choose a square grid whose two line directions satisfy \(|d\cdot v|=1/\sqrt2\). Translate it generically so that its lines miss every critical zero of \(f\), possible because these zeros are discrete for a nonzero planar Helmholtz field. Each curve has a glancing point in a covering disk and therefore intersects a grid line within distance two of that disk. This intersection is a regular nodal point. Two complete smooth wall curves sharing a regular nodal point coincide: the unique regular branch propagates globally, including through an isolated critical zero where different planar branches have distinct tangents. [Propagation of wall branches](../entire-phase-glancing-test.md)

Here is a uniform count of the line intersections. For either grid direction orient \(v\) so that \(c=d\cdot v=1/\sqrt2\). In the restriction \(u(t)=f(x_0+t v)\), the mean of \(u(t)e^{-ict}\) over \([-T,T]\) has one term of modulus \(1/2\), an opposite atom of modulus at most \(1/(4cT)\), and a diffuse term of modulus at most
\[
 A\left(\int_{S^1}|\operatorname{sinc}(T(\theta\cdot v-c))|^2\,dS_\theta\right)^{1/2}
 \le C A/\sqrt T \quad(T\ge1).
\]
For the last bound the projection of circular measure has bounded density near \(c\in(-1,1)\), and the squared sinc is integrable. Away from that neighborhood use its \(O(T^{-2})\) bound. Taking \(T=C B\) sufficiently large yields a real \(|t_0|\le T\) with \(|u(t_0)|\ge1/4\), uniformly in \(x_0\). On the complex line, \(|u(t)|\le(1+\sqrt{2\pi}A)e^{|\Im t|}\). On an interval \([-r,r]\), Jensen’s formula centered at \(t_0\), with inner radius \(r+T+1\) and twice that outer radius, bounds the number of zeros by \(C(r+T+\log(2+A))\), counting multiplicity.

Each disk enlarged by two meets at most \(C(1+R)\) grid lines, each in an interval of half-length at most \(R+2\). Since \(R=C B^2\) and there are at most \(C B\) disks, their line intersections count at most \(C B^5\) distinct smooth wall curves. A bounded regular closed solid of connected exterior is determined by its boundary components. Choosing a subset gives the planar assertion of (2).

The estimates require a literal entire physical quadrature. An arbitrary measured column need not have one. Even at an exceptional column the bounds can exceed one, and no argument here decides whether such a column can occur for a smooth obstacle or whether two obstacles can realize it.
