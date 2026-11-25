# One isolated finite-regularity mark detects a buried soft rival

Let \(T\) be a bounded sound-soft solid in \(\mathbb R^n\), \(n\ge2\), with \(C^2\) boundary and connected exterior. A geometric condition at a single point on a boundary component forces that entire component to be shared by every **contained** equal-data rival, at every positive frequency and every real traveling-plane incidence. The mark may be the only point on a closed strictly convex wall where the wall fails to be real analytic, and may have only two continuous derivatives.

Use orthonormal coordinates at a marked point in which the wall is \(z=f(y)\), \(f(0)=0\), \(Df(0)=0\), and \(y\in\mathbb R^{n-1}\) is tangential. A strictly buried rival requires **both** of the following properties for one nonzero homogeneous real polynomial \(Q(y)\).

1. For every \(y\) with \(Q(y)\ne0\), the **signed** restriction \(r\mapsto f(ry)\) has a convergent power series through \(r=0\).
2. At every order \(j\), the coefficient of \(r^j\) in that series, as a function of \(y\) on \(Q\ne0\), is a homogeneous rational function of degree \(j\). Its denominator can be chosen to be a power of this same polynomial \(Q\).

Consequently a mark suffices when the signed restrictions fail to be analytic on a set of tangent directions contained in no proper algebraic cone. A single nonzero homogeneous term of noninteger degree after an ordinary lower Taylor polynomial also suffices, provided the asymptotic coefficient is continuous on the unit sphere. For an integer degree, a homogeneous angular coefficient that does not agree with a rational homogeneous function off any algebraic cone suffices, even if **all** the signed restrictions at the mark are analytic. Marks of these different kinds can be used on different components.

## Proof from the first nonzero harmonic polynomial

Assume a contained equal-data rival misses a whole boundary component. Its physical total is analytic on a neighborhood of each point of that component, and equals the true total on the connected true exterior. Thus \(v=\Re U_{\rm rival}\) is real analytic on a neighborhood of the mark, vanishing on its \(C^2\) graph. It is a nonzero germ by unique continuation to infinity and the incident cosine. The same local argument below holds on any \(C^1\) graph in the zeros of a nonzero analytic real Helmholtz solution.

Write \(v=\sum_{\ell\ge m}H_\ell(y,z)\) as a convergent sum of homogeneous Taylor polynomials, \(H_m\ne0\). The Helmholtz equation makes \(H_m\) harmonic. Substitution of the tangent graph gives \(H_m(y,0)=0\) for all \(y\), by dividing by \(r^m\) and letting \(r\to0\). Put \(Q(y)=\partial_z H_m(y,0)\). It cannot vanish identically. A harmonic polynomial with zero value and zero normal derivative on the plane is identically zero by expanding its coefficients in \(z\) and using \(\partial_z^2 H_m=-\Delta_y H_m\).

Fix \(y_0\) with \(Q(y_0)\ne0\). In \((r,y,h)\) near \((0,y_0,0)\),
\[
          \Phi(r,y,h)=r^{-m}v(ry,rh)
                =\sum_{s\ge0}r^s H_{m+s}(y,h)
\]
is real analytic, with \(\Phi(0,y,0)=0\), \(\partial_h\Phi(0,y_0,0)=Q(y_0)\ne0\). Its unique small root \(h(r,y)\) is analytic. Since \(f(ry)/r\to0\) as \(r\to0\) from either sign, this root gives \(f(ry)=r h(r,y)\). The coefficient of \(r^s\) in \(\Phi(r,y,h(r,y))=0\) is \(Q(y)[r^s]h\) plus a polynomial in \(y\) and the coefficients of \(h\) at orders smaller than \(s\), for \(s\ge1\). The zero constant term starts the recursion. This proves a single rational expression for each coefficient on all of \(Q\ne0\), with only powers of \(Q\) in its denominator. Homogeneity follows by replacing \(y\) by \(\lambda y\) in \(f(ry)\), including negative \(\lambda\). These conclusions give the claimed asymptotic obstructions by comparison on every good ray.

A contained rival touching the true component has same-side exposed contact at that point, hence shares the whole component. If the mark violates either property, the alternative in which the rival misses the component has just been excluded. With one such mark per component, every contained rival is therefore the true obstacle. [Contact propagation](../Schiffer_Ansh/scratchpad/contact-audit.md)

The earlier scalar example with a nonanalytic \(C^2\) zero graph has leading correction \(-P_M(y)/|y|^2\), exactly a homogeneous rational coefficient. It shows why the presence of a single isolated nonanalytic point without examining its germ requires additional information in dimensions \(n\ge3\). The general codimension-three stratification obstruction additionally applies to walls with a sufficiently large set of nonanalytic points. [Scalar example, Experiment 3](../Schiffer_Ansh/scratchpad/nodal-marker-regularity.md) · [Nodal-stratum test, Section 3](../Schiffer_Ansh/scratchpad/connected-field-review.md)

## A single analytic test arc, including an exceptional direction

For **every** real-analytic base arc \(r\mapsto\gamma(r)\) through the origin, the two one-sided restrictions \(f(\gamma(r))\) of a wall continued through by a buried rival have convergent Puiseux series. Their exponents may be different on the two sides. One arc exhibiting a logarithm, an irrational first exponent, or nontrivial flatness relative to an analytic graph therefore suffices. This includes arcs wholly in the exceptional cone \(\{Q=0\}\).

This fact only needs continuity of the graph and a nonzero analytic equation \(v(y,f(y))=0\). Choose a fixed tangent vector \(b\) for which \(v(sb,z)\) is not identically zero in \((s,z)\). The function \(B(r,s,z)=v(\gamma(r)+sb,z)\) is then analytic and nonzero. Remove its largest common power of \(s\) in the convergent power series ring to form \(\widetilde B\); the specialization \(A(r,z)=\widetilde B(r,0,z)\) is not identically zero. For \(s\ne0\), \(\widetilde B(r,s,f(\gamma(r)+sb))=0\). Continuity gives \(A(r,f(\gamma(r)))=0\), even if the original specialization \(v(\gamma(r),z)\) vanished identically. Divide out the largest power of \(r\) in \(A\) as well. Its value at \(r=0\) is now a nonzero analytic function of \(z\) vanishing at \(z=0\). Weierstrass preparation in \(z\) and the convergent plane-curve Puiseux parametrization give finitely many one-sided root branches. Distinct branches do not intersect sufficiently near \(0\) on either punctured half-interval, so the continuous choice \(f(\gamma(r))\) follows one branch there. One may alternatively apply analytic curve selection to the locally semianalytic plane curve comprising these finitely many branches. [Bierstone and Milman on semianalytic curves and uniformization](https://www.numdam.org/item/PMIHES_1988__67__5_0/)

The arc test is independent of the two generic-direction conditions above. For example in tangential dimension at least two, letting \(\rho=|y|\), take
\[
      f(y)=\rho^{10}
          \log\!\left(\frac{y_1^2+\rho^4}{y_1^2+\rho^6}\right),
              \qquad f(0)=0 .
\]
This germ is real analytic off the origin and \(C^2\) through it. Each log factor before subtraction is \(O(1+|\log\rho|)\), and its first and second derivatives are \(O(\rho^{-3})\) and \(O(\rho^{-6})\), respectively. These estimates follow by writing each denominator as a sum of squares or from \(|\nabla(y_1^2+\rho^{2j})|\le C(y_1^2+\rho^{2j})^{1/2}\) for \(j=2,3\). Hence the first two derivatives of \(f\) extend continuously by zero. For \(y_1\ne0\), the logarithm along \(ry\) expands as the difference of \(\log(1+r^2\rho^4/y_1^2)\) and \(\log(1+r^4\rho^6/y_1^2)\). Both generic-direction conditions hold with \(Q=y_1\). Along any nonzero direction in \(y_1=0\), the restriction contains the term \(-2|ry|^{10}\log|r|\), which has no convergent Puiseux expansion. This wall cannot be the zero trace of an analytically continued field.

## Uniform bands without any contact with the reference

For a fixed reference \(S\) whose physical exterior nonzero set is connected throughout a compact band of illuminations, every sufficiently small inward change **in volume** possessing one of these marks on every component is identified against every admissible rival throughout that band. Indeed the inward-volume theorem first establishes containment, and the local argument above closes every contained candidate. Thus positive clearance of the whole changed wall from the whole reference wall is permitted. The same local test applies whenever another argument has established containment at the prescribed illumination. [Inward volume and exterior containment](inward-volume-and-wall-contact.md)

For explicit strictly convex examples take \(S\) to be the unit ball, write \(p=e_n\), and use the polar radius
\[
  R_\epsilon(\theta)=1-\epsilon\{2+(1-\theta_n)^{\alpha/2}G(\theta)\},
       \qquad 2<\alpha<3 ,
\]
where \(G\) is any fixed positive real-analytic function on the unit sphere. At small \(\epsilon>0\) these are strictly convex \(C^2\) solids compactly contained in \(S\), and the volume deficits tend to zero. There is just one nonanalytic point, at \((1-2\epsilon)p\). At that point, compare with the analytic sphere of radius \(r_0=1-2\epsilon\). For fixed nonzero tangential \(y\), in signed tangent distance \(r\) the difference of graph heights is
\[
       -\epsilon\,2^{-\alpha/2}r_0^{-\alpha}G(p)
                           |ry|^\alpha+o(|r|^\alpha).
\]
Indeed the positive-height graphs have heights \(\sqrt{R^2-|ry|^2}\), the angular tangent coordinate is \(ry/R\), and \(1-\theta_n=|ry|^2/(R^2(1+\theta_n))\). The difference between the two square roots equals \(R-r_0\) times a factor tending to one. The resulting mark works on every tangent line. The analytic factor \(G\) may be chosen without any continuous rotational symmetry. On every prescribed \(0<k\le k_+\), choosing \(\epsilon>0\) sufficiently small identifies each of these solids by each individual direction and frequency. The compact-band result and the uniform low-frequency capacity bound give this last frequency range. [Small-capacity uniqueness](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

For an example passing the signed-line analyticity test in every tangent direction, in dimension \(n\ge3\) replace the preceding perturbation term by
\[
        (1-\theta_n)^{M/2}
          \exp\!\left(\frac{\theta_1^2}{1-\theta_n}\right)G(\theta),
              \qquad M\ge4 \text{ even},
\]
extended by zero at \(p\). In polar coordinates centered at \(p\) on the tangent plane the exponential has a smooth bounded angular profile with all radial-angular derivatives bounded up to radius zero, since \(\theta_1^2/(1-\theta_n)=(1+\theta_n)\omega_1^2\). The product is \(C^{M-1}\) at the mark, by differentiation in polar coordinates. Along any signed tangent line the choice of signed angular radius makes \(\omega_1^2\) constant and the entire radius function analytic. The physical tangential coordinate on that line has nonzero first derivative in the signed angular coordinate, so the wall graph along it is also analytic. Compared with the analytic sphere, its first nonzero changed coefficient is a nonzero constant times
\[
             |y|^M\exp\!\left(2y_1^2/|y|^2\right).
\]
This function cannot agree with a rational function on a nonempty real open subset. Such an identity would extend on the full real punctured space after clearing denominators by real analyticity. On a generic affine complex line \(y=a+tb\), the quadratic \(\sum y_j^2\) has simple complex roots missing \(y_1=0\), and a nonzero proposed denominator is not identically zero on the line. The exponential has essential singularities at the roots, which multiplication by the polynomial \((\sum y_j^2)^{M/2}\) preserves. This contradicts meromorphic rational continuation on the line. The same strict convexity, positive separation, and single-measurement conclusions follow. The argument imposes no conditions at other points of the test obstacle or at points of a rival wall.

## What arbitrary nonanalytic marks force on a rival's topology

There is a stronger conclusion when the exterior nonzero set of \(T\) is connected, as established in the small inward-volume regime. In dimensions \(n\ge3\), let \(K\subset T\) be an equal-data rival omitting a boundary component of \(T\) with **any** nonanalytic \(C^2\) point. Then the restriction
\[
            H^{n-2}(\overline T;\mathbb Z_2)
                 \longrightarrow H^{n-2}(\overline K;\mathbb Z_2)
\]
is nonzero. In particular, when \(H^{n-2}(\overline T;\mathbb Z_2)=0\), arbitrary nonanalytic \(C^2\) marks suffice, one per component. This applies to a finite union of topological balls, irrespective of geometric complexity. The analogous conclusion holds among rivals with \(H^{n-2}(\overline K;\mathbb Z_2)=0\), even if the reference has nontrivial topology. In the plane arbitrary nonanalytic marks already suffice by the simple harmonic tangent directions.

Indeed form the line bundle of the real analytic greatest common divisors of the two physical quadratures on \(E_K\), with transition functions the nonvanishing real analytic units. On \(E_T\) this restricts to the divisor bundle of the true field, since the fields agree there. If the restriction bundle is orientable, connectedness of the exterior nonzero set implies that \(E_T\) contains no open common nodal hypersurface. Its density and connectedness give the recovered regular region \(R=E_T\). At any point of the missed wall, the rival extends analytically, and \(E_T\) has an interior tangent ball from the \(C^2\) geometry. The recovered-wall tangent-ball argument makes that wall analytic at the point, including when both fields have critical zeros there. Thus the first Stiefel–Whitney class of the restricted bundle is nonzero. It is the pullback of the class on \(E_K\), forcing the inclusion \(H_1(E_T;\mathbb Z_2)\to H_1(E_K;\mathbb Z_2)\) to be nonzero. Adding infinity leaves these first homology groups unchanged in \(n\ge3\); naturality of Alexander duality gives the stated restriction map. The compact smooth solids have the same Čech and ordinary cohomology groups here. [Recovered-wall orientation and tangent-ball arguments, Sections 2 and 4](../Schiffer_Ansh/scratchpad/recovered-soft-wall-regularity.md)

In particular the strictly convex examples above also satisfy the orientation test. The earlier recovered-wall result gives the fractional-power example near a ball in a \(C^2\) neighborhood. The local rational and Puiseux obstructions proved here work directly on a germ without orientation or global connectedness assumptions, and combine with exterior containment even when the restriction map permits nontrivial topology.
