# A polygon forced by one wave on a polynomial oval

Let \(m\ge4\), \(0<\epsilon<m^{-2}\), \(f(t)=t+\epsilon t^m\), and \(D=f(\mathbb D)\). This is a strictly convex real-analytic planar sound-soft obstacle. Put \(N=m-1\), \(R=1+\epsilon\), \(b=1-\epsilon\), and \(e_j=\exp((2j+1)\pi i/N)\) for \(0\le j<N\). Define \(r\in(0,1)\) and \(q\) by
\[
 \epsilon\sum_{h=0}^{m-1} r^{m-1-2h}=1,\qquad q=r-\epsilon r^m.
\]
The sum decreases strictly from infinity to \(m\) on the unit interval, by pairing reciprocal powers.

**Forced segments.** At every \(k>0\), if a bounded sound-soft solid \(K\Subset D\) with \(C^2\) boundary and connected exterior has the same far field for one prescribed incident plane wave, then
\[
                 K\cap [q e_j,b e_j]\ne\varnothing\qquad(0\le j<N).
\]
Here \(K\) includes its boundary. The body can be disconnected, and it need not share any symmetry of \(D\). For a candidate in an arbitrary position, the corresponding necessary condition is that it meet every infinite ray \(\{s e_j:s\ge q\}\). In both statements the proof applies to any single nonzero entire incident Helmholtz field.

**Exclusion on an explicit frequency interval.** Set
\[
 \delta=R-q+2R\sin\big(\pi/(2N)\big),\qquad a=q\cos(\pi/N).
\]
One wave distinguishes \(D\) from every strictly buried star-shaped solid with \(C^2\) wall for \(0<k<1/(2\delta)\). The star center is arbitrary. For convex buried solids the conclusion holds for \(0<k<\pi\sqrt{a/R}/(R-a)\). Both tests allow every nonzero entire incident field. For traveling plane waves the endpoints can be included.

## Continuing along a clear physical ray

The bound \(m\epsilon<1\) makes the perturbation of the identity a strict Lipschitz contraction on a disk slightly larger than the unit disk, so \(f\) is univalent there. Positive curvature follows from \(\Re(1+t f''/f')>0\) on \(|t|=1\), since \(|tf''/f'|\le m(m-1)\epsilon/(1-m\epsilon)<1\). In particular the ray in direction \(e_j\) meets the boundary exactly at \(be_j\).

Fix one such direction \(e\), and write \(g(s)=s-\epsilon s^m\). In the complex characteristic coordinates \(z=x+iy, w=x-iy\), the wall is locally parametrized by \((f(t),f(1/t))\), as the coefficients of \(f\) are real. At \(t=se\), its coordinates are \((e g(s),\bar e g(1/s))\). The equation defining \(r\) says \(g(r)=g(1/r)=q\). On \([r,1]\), \(g\) is strictly increasing. On \([1,1/r]\), concavity gives \(g\ge\min(g(1),g(1/r))=q\). Thus both characteristic coordinates, after conjugating the second, stay on the same real physical ray beyond \(qe\) as \(s\) decreases from 1 to \(r\). They meet at the physical point \(p=qe\).

Suppose that ray misses \(K\). The physical wall point \(be\) is accessible from infinity along the open ray outside \(D\). Rellich's lemma and continuation equate the two totals on the common exterior adjacent to that point. Hence the field of \(K\) has an analytic germ at \(be\) vanishing on a real arc of the wall of \(D\). Choose a real quadrature \(v\) of this field nonzero on the connected exterior of \(K\). Such a quadrature exists since a nonzero entire incident field cannot itself be outgoing. The following continuation returns the **physical** germ of \(v\) at \(p\).

Take a narrow simply connected physical tube around the compact real segment joining all the coordinate images, disjoint from \(K\). In the product of this tube with its complex conjugate the outgoing and incoming physical boundary layers of \(K\) are holomorphic on the determinations from the diagonal. Indeed for each boundary source \(y\) the squared kernel argument is \((z-y)(w-\bar y)\), which never vanishes there. Its logarithm has the physical real value on the diagonal and extends throughout the product. Continuation and differentiation under the boundary integral are valid locally uniformly in the compact source wall by positive clearance. The same construction works for one normal derivative of the kernel. The incident field and its conjugate are entire in the characteristic variables (for a general entire real-space Helmholtz solution this follows, for example, by the harmonic lift and complexification on arbitrarily large balls). The resulting holomorphic quadrature agrees on the entire real diagonal of the tube with its native field, by analytic continuation. Its restriction to the parametrized curve vanishes from \(s=1\) through \(s=r\) by the one-variable identity theorem. [Earlier real double-point test for rational interior maps](rational-interior-wall-source-balance.md)

The tangent of this curve at \(s=r\) violates the necessary condition \(|z'|=|w'|\) for a zero branch at a physical point of a real planar Helmholtz field. To check this, put \(S(s)=\sum_{h=0}^{m-1}s^{m-1-2h}\). The derivative at \(r\) of
\[
  g(s)-g(1/s)=(s-s^{-1})(1-\epsilon S(s))
\]
is strictly negative because \(r-r^{-1}<0\) and \(S'(r)<0\). Thus \(g'(r)+r^{-2}g'(1/r)<0\), whereas \(g'(r)>0\), giving \(|r^{-2}g'(1/r)|>g'(r)\). For the required tangent condition, the first nonzero Taylor polynomial of the physical real quadrature at its zero has positive degree \(h\) and is real harmonic, by the Helmholtz equation. In the centered characteristic coordinates it is \(A(z-p)^h+\bar A(w-\bar p)^h\) with \(A\ne0\). Vanishing along the curve gives \(A(z')^h+\bar A(w')^h=0\), which implies equality of the two moduli. This contradiction proves the ray condition. With strict burial the portion beyond \(be\) misses the solid automatically.

## From the ray hits to the spectrum

Choose hits \(s_j e_j\) with \(q\le s_j\le b\). Their convex hull contains the origin, since \(\sum_j e_j=0\) gives a positive combination of the hits summing to zero. It therefore contains the polygon with vertices \(qe_j\), including the closed disk of radius \(a\). Convexity of \(K\) puts that disk in its actual material. The shell \(D\setminus K\) then embeds in \(B_R\setminus\overline{B_a}\). Extending a Dirichlet trial by zero, unweighted one-dimensional Dirichlet Poincaré on each radial interval \((a,R)\) and \(a\le s\le R\) in the area element give \(\lambda_1\ge (a/R)\pi^2/(R-a)^2\).

For a star-shaped \(K\), let \(c\) be any star center. Each point \(y\) of the circle of radius \(R\) lies within \(\delta\) of a hit, by first taking the nearest angle and then moving radially. Every point of \(B_R\) lies on \([c,y]\) for some such \(y\). For \(x=(1-t)c+t y\), use the hit \(h\) near \(y\). Then \((1-t)c+t h\in K\) and \(\operatorname{dist}(x,K)\le t\delta\). The inradius of the doubly connected shell is consequently at most \(\delta\). Osserman's theorem for connectivity two gives \(\lambda_1(D\setminus K)\ge1/(4\delta^2)\). [Osserman, Theorem 8, p. 440](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1978.1/ICM1978.1.ocr.pdf)

At a match the inner total is a nonzero Dirichlet eigenfunction of this shell at \(k^2\), by equality in the exterior and the two wall traces. This proves both bounds. For a traveling incidence its two real quadratures are linearly independent on the connected shell, by continuation to infinity, where every nontrivial real quadrature of the incident wave has nondecaying oscillations. Simplicity of the first Dirichlet eigenvalue thus gives \(k^2>\lambda_1\) and excludes equality in the two tests.

## A fixed search disk also permits overlapping solids

More generally let the competing solid lie anywhere in \(\overline B_M\), \(M\ge R\). For a star-shaped competitor the traveling-wave exclusion holds for
\[
       k\le\frac{1}{2\,[M-q+2M\sin(\pi/(2N))]}.
\]
For a convex competitor it holds for \(k\le \pi\sqrt{a/M}/(M-a)\). The value \(M=R\) gives the two stated cutoffs even with no nesting assumption. An arbitrary nonzero entire illumination suffices with strict inequalities.

Indeed both solids meet each specified ray at a radius between \(q\) and \(M\), by the unrestricted ray test for the competitor and by the explicit boundary points for the true solid. If the solids are distinct, orient them so that one has an open material ball outside the other, denoted by \(K_0\). In the exterior of \(K_0\) the material ball lies in a bounded connected discrepancy chamber \(C\), a component of the complement of the closure of the unbounded joint exterior there. The native total restricted to \(C\) gives a nonzero Dirichlet eigenfunction at \(k^2\). On \(\partial C\) the native field has zero trace from its own wall or from exterior agreement at the other wall. Its scalar quadratures belong to \(H^1_0(C)\) even for touching or intersecting walls, by truncating their positive and negative parts above positive levels. For a traveling wave they are independent on the connected chamber. [Dirichlet discrepancy chamber argument](finite-waves-for-arbitrary-regular-closed-solids.md)

The chamber is in \(B_{M+\eta}\setminus K_0\) for every \(\eta>0\). The true oval is convex as well as star-shaped, so the native solid has the required geometry in either orientation. If star-shaped, interpolation from its star center to the ray hits bounds the inradius of this larger doubly connected domain by \(M+\eta-q+2(M+\eta)\sin(\pi/(2N))\). If convex, it contains the disk of radius \(a\), so the larger domain is contained in a circular annulus. Domain monotonicity and \(\eta\downarrow0\) prove the two bounds. The discrepancy argument starts only for distinct solids, so an equal copy is allowed in the search disk.

For example, fix \(A>2\) and set \(\epsilon=m^{-A}\). Since \(S(r)\ge r^{-(m-1)}\), we have \(r\ge m^{-A/(m-1)}\) and \(R-q\le 2m^{-A}+A\log(m)/(m-1)\). Both exclusions consequently reach wavenumbers at least \(c_A m/\log m\) on unit-scale ovals. Taking \(A\) greater than any prescribed finite derivative order gives convergence of those boundary parametrizations to the unit circle in that norm. Taking \(\epsilon=\exp[-(\log m)^2]\) gives convergence in every fixed smooth norm along a single sequence and an explicit frequency band growing at least as \(c m/(\log m)^2\). At higher frequencies the ray and convex-hull conditions still apply. They allow buried rivals with sufficiently large reach in the specified directions and a suitable shell eigenvalue.

## Material inclusion without a search region

Let \(K\) be a star-shaped rival of arbitrary position and size, and put
\[
 G=\left(1-\frac1m\right)(m\epsilon)^{-1/N},\qquad
 M_*=\max(R,G),\qquad
 h=\max_{u\in\{b,R\},\ s\in\{q,M_*\}}
 \sqrt{(u-s)^2+4us\sin^2\!\big(\pi/(2N)\big)}.
\]
If one traveling wave gives equal data at \(k\le 1/(2h)\), then \(\overline D\subset K\). In particular it identifies \(D\) among all star-shaped solids of area at most \(|D|\). For an arbitrary nonzero entire incident field the same conclusions hold with a strict frequency inequality.

Take any star center \(c\) of \(K\) and its convex hull with the true solid, \(P=\operatorname{conv}(\{c\}\cup\overline D)\). For each ray from \(c\) meeting \(\overline D\), let \(y\) be its last point there. If \(y\notin K\), the open ray beyond \(y\) is in the unbounded common exterior. Thus the physical field of \(K\) vanishes on a true wall germ at \(y\). Choose the nearest marked axis in polar angle about the origin. The wall arc from \(y\) to its marked point \(be_j\) spans at most \(\pi/N\) in polar angle and lies in \(b\le |x|\le R\), by convexity and the boundary parametrization. Both coordinate tracks of the transported wall from that point lie in \([q,G]e_j\). Indeed \(G\) is the maximum of \(g(s)=s-\epsilon s^m\) on \([1,1/r]\), since \(g'(1)>0>g'(1/r)\). Every point on the joining arc and the tracks is within \(h\) of \(y\) by the cosine rule. The squared distance at fixed angular separation is convex in each of the two radii. If \(\operatorname{dist}(y,K)>h\), the physical wall zero propagates along the clear arc by real analyticity, then along the two clear tracks by the product-tube argument above. This gives the forbidden tangent at \(qe_j\). Hence each far endpoint is within \(h\) of \(K\).

Every point of \(P\) lies on some segment \([c,y]\). Interpolation between \(c\) and a nearest point of \(K\) to \(y\) gives \(\operatorname{dist}(x,K)\le h\) everywhere on \(P\). If \(D\) has material outside \(K\), choose the connected discrepancy chamber \(C\) in the exterior of \(K\) containing an open ball of that material. The native field of \(K\) restricts to a nonzero Dirichlet eigenfunction on \(C\), as in the preceding section. Every exterior point of \(K\) outside \(P\) escapes along its outward ray from \(c\), since hitting \(\overline D\) ahead would place the point in \(P\). Thus \(C\subset P\). For \(\eta>0\), take the component of \(\{x:\operatorname{dist}(x,P)<\eta\}\setminus K\) containing \(C\). It has inradius at most \(h+\eta\). Its connectivity is at most two because the complement of the full open set in the sphere is the union of the connected solid \(K\) and the connected exterior of the convex neighborhood. Passing to a component fills in the other components and cannot increase that count. The planar inradius estimate and Dirichlet monotonicity now give \(\lambda_1(C)\ge 1/(4h^2)\) on letting \(\eta\downarrow0\). Independence of the traveling wave's quadratures on \(C\) gives the endpoint as before.

For an **arbitrary-position convex rival**, the infinite ray hits alone put \(\overline B_a\subset K\), by the same positive-combination argument used for the buried polygon. Both solids contain the origin, so their union is star-shaped and its exterior is connected. If \(D\) has material outside \(K\), its discrepancy chamber in the exterior of \(K\) therefore lies in \(B_R\setminus\overline B_a\). Every such chamber has first eigenvalue at least
\[
 \max\left\{\frac{a\pi^2}{R(R-a)^2},\quad
             \frac{\pi^2}{(R-a)^2}-\frac1{4a^2}\right\}.
\]
For the second bound substitute \(v(s)=\sqrt{s}\,u(s)\) along each radius in the annular Dirichlet energy. The radial form becomes \(\int_a^R (|v'|^2-|v|^2/(4s^2))\,ds\), while the mass is \(\int_a^R |v|^2\,ds\). Interval Poincaré gives the claim. Thus every matching convex rival contains \(\overline D\) when \(k\) is at most the square root of this bound, with strict inequality sufficient for general entire illumination.

For \(m=1000\), \(\epsilon=10^{-9}\), one obtains \(q\simeq0.98278682\), \(G\simeq1.01291148\), and \(h\simeq0.01749322\). The arbitrary-position inclusion conclusions hold through \(k=28.58\) for star-shaped rivals and through \(k=182.45\) for convex rivals. They apply at unrestricted area when the rival misses any true material. A strictly enclosing solid already meets the forced segments, and its exterior field has no accessible true wall germ.
