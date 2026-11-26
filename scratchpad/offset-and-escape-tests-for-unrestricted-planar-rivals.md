# Geometric tests on the full list of planar sound-soft rivals

Let \(K\) be any bounded planar sound-soft solid with \(C^2\) wall and connected exterior, possibly with multiple material components. Suppose it matches the full complex far field of a strictly convex oval \(D\) for a single traveling plane wave at \(k>0\). The only input about the true oval in the first test is a number \(h>0\) such that
\[
       p\in\partial D\cap\partial G\quad\Longrightarrow\quad
                    \operatorname{dist}(p,K)\le h ,
       \qquad G=\text{unbounded component of }
                       \mathbb R^2\setminus(\overline D\cup K).       \tag{1}
\]
The [wall-node calculation](polynomial-wall-nodes-order-all-star-shaped-rivals.md) supplies the **same** \(h=C_{F,A}\log(m)/m\) for every matching \(K\), direction, and frequency when \(D=(F(t)+m^{-A}t^m)(\mathbb D)\). For the [symmetric polynomial example](forced-radial-segments-for-polynomial-ovals.md) one can instead use the explicit number \(h\) from its cosine-rule estimate. That proof only requires accessibility at the point being tested. No assumption on the star centers, component count, or curvature of \(K\) enters (1).

## Fill the holes of a single offset

Put \(K_h=\{x:\operatorname{dist}(x,K)\le h\}\) and let \(H\) be the union of \(K_h\) with every bounded component of its complement. Then
\[
     \operatorname{fill}(\overline D\cup K)\subset H,\qquad
     b_h(K)=\max_{x\in H}\operatorname{dist}(x,K).
\]
Indeed, if a point of \(\overline D\) belonged to the unbounded open component of the complement of \(K_h\), it could follow a path to infinity there. The last contact with \(\overline D\) would be a point of \(\partial D\cap\partial G\) strictly farther than \(h\) from \(K\), contrary to (1). Thus this entire unbounded component misses \(K\cup\overline D\). It belongs to \(G\), which also proves the assertion after filling.

If \(K\) has \(M\) material components, one has the necessary inequality
\[
   \overline D\not\subset K \quad\Longrightarrow\quad
                   k > \frac{1}{(M+1)b_h(K)} .                       \tag{2}
\]
For a nonenclosure take the bounded connected discrepancy \(L\) in \(E_K\setminus\overline G\) meeting an open ball of true material outside \(K\). As in the wall-node proof, \(L\) supports two independent real Dirichlet eigenfunctions at \(k^2\), hence \(k^2>\lambda_1(L)\). Since \(L\) is open, it lies in one component \(W\) of \(H^\circ\setminus K\). Its enclosing domain \(W\) has inradius at most \(b_h(K)\). In the sphere the complement of \(H^\circ\setminus K\) consists of the closure of the connected outside of \(H\), together with \(K\). This union has at most \(M+1\) components; taking a single complementary domain \(W\) cannot increase their number. For the latter assertion, each discarded open component has nonempty frontier contained in this closed union, so its closure attaches to at least one component of the union. Apply Osserman's bound to \(W\), using the simply connected estimate if appropriate, and use \(\lambda_1(L)\ge\lambda_1(W)\). [Osserman, Theorems 7–8, p. 440](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1978.1/ICM1978.1.ocr.pdf)

Croke's sharper connectivity estimate gives \(k>1/(\sqrt{2(M+1)}\,b_h(K))\) by the same proof: for connectivity \(q\ge2\) its squared-frequency lower bound is \(1/(2q b_h(K)^2)\), and for \(q=1\) the simply connected bound \(1/(4b_h(K)^2)\) suffices since \(M\ge1\). [Croke, *The first eigenvalue of the Laplacian for plane domains*](https://doi.org/10.2307/2044213)

There is also a spectral test with no component-count factor. For at least one component \(W\) as above, a nonenclosing match requires
\[
              \lambda_3(W)\le k^2,\qquad
                        |W|\ge 2\pi j_{0,1}^2/k^2 .
\]
Indeed on the connected \(L\) there is a first eigenvalue strictly below the common eigenvalue of the two independent quadratures. Apply the min-max principle to these three modes extended by zero into \(W\). A real mode at \(k^2\) changes sign, and its two sign sets each satisfy the ordinary planar Faber–Krahn area bound. Both tests concern a domain specified by \(K\) and \(h\).

In particular a connected rival for which \(K_h\) has connected exterior has \(b_h(K)=h\). It must enclose the true body whenever \(k\le 1/(2h)\). The same threshold holds for **any number** of components \(K_i\) if their pairwise distances exceed \(2h\) and each \((K_i)_h\) has connected exterior. In fact the disjoint compact offset components are full planar continua. Their finite union has connected exterior, for example by Alexander duality on the sphere in degree one, applied separately to the disjoint compact components. Now \(L\) is confined to just one \(((K_i)_h)^\circ\setminus K_i\). This region's complementary domains have connectivity at most two. This gives the same bound independently of the number of bodies.

If, additionally, the boundary of each component has reach greater than \(h\), each comparison annulus has inradius at most \(h/2\). Follow the normal from a point at offset distance \(s\) in either direction to the two boundaries; one of \(s,h-s\) is at most \(h/2\). The count-independent inclusion test then holds up to \(k=1/h\).

## A bottleneck required of every nonenclosing match

For the polynomial ovals above there is \(a>0\), independent of \(m,K,k,d\) for large \(m\), with the following property. If \(K\) misses true material there exists \(x\in L\) with
\[
       \operatorname{dist}(x,\partial D)\ge a/k .
\]
From that point, every path in \(E_K\) to infinity reaches an accessible true wall point \(p\) at distance at most \(h\) from \(K\), after traveling at least \(a/k\). This conclusion imposes no restriction on the number of components of \(K\).

To see the depth bound, set \(T_r=\{y:\operatorname{dist}(y,\partial D)<r\}\). For small \(r\), uniform \(C^2\) convergence to a regular strictly convex curve gives an embedded two-sided normal collar of fixed radius with Jacobian between \(1/2\) and \(3/2\). A uniform tubular radius follows from the curvature bound in local graph charts and positive separation of non-neighboring boundary arcs. The Dirichlet interval inequality on each normal gives \(\lambda_1(T_r)\ge \pi^2/(12r^2)\). For \(r\ge r_0\), all the true bodies lie in one disk \(B_R\) and \(T_r\subset B_{R+r}\). Thus \(\lambda_1(T_r)\ge c_F/r^2\) for every \(r>0\), reducing \(c_F>0\) if needed. Choose \(a^2<c_F\). The mode in \(L\) precludes \(L\subset T_{a/k}\). For any escaping path from the resulting \(x\), its first meeting with \(\overline G\) is in \(E_K\cap\partial G\) and on \(\partial D\). Apply (1) there and use the distance from \(x\) to the wall. The point \(x\) need not lie at positive distance of order \(1/k\) from \(K\) itself.

For example suppose each exterior point of \(K\) has a curve to infinity, parametrized by arclength \(s\) from that point, with \(\operatorname{dist}(\gamma(s),K)\ge s/J\). Then every matching rival missing true material must satisfy \(kJh\ge a\). On the band \(k<a/(Jh)\), one prescribed wave selects the truth by smallest area among all rivals with that exterior escape bound. This includes non-star-shaped and disconnected geometries. At any admitted enlargement the area gap from the [two real quadratures](polynomial-wall-nodes-order-all-star-shaped-rivals.md) still applies.

## Two-sided uniqueness for connected rivals

For the explicit symmetry-free family \(f_m(t)=t+m^{-A}(t^2+i t^3+t^m)\), take \(A>6\). There exist \(c_A>0,m_A<\infty\) such that, for every \(m\ge m_A\) and \(0<k\le c_A m/\log m\), one prescribed traveling wave also identifies \(D_m\) against **every connected** admissible rival \(K\) for which \(K_h\) has connected exterior, with \(h=C_A\log(m)/m\). The area, curvature and placement of \(K\) are unrestricted. The same two-sided conclusion holds on the stated band under the more general spectral condition that every component \(W\) of \(H^\circ\setminus K\) has \(\lambda_3(W)>k^2\). Alternatively an exterior escape bound \(J\) suffices when \(kJh<a\). These conditions are tested separately.

Indeed each condition already gives \(\overline D_m\subset K\), reducing \(c_A\) so that \(2kh\le1\) in the offset case. On the bounded low-frequency range, the disk compactness and small-capacity estimates give the opposite inclusion. At higher frequencies the constructed escaping curve starts on the true wall with nonzero field along its whole open length, excluding strict enclosures. A touching enclosure shares the true wall by same-side Dirichlet contact and propagation. Connectedness and connected exterior now give equality of solids. For a disconnected enclosure the comparison identifies the whole component containing the true body; an exact common component together with additional disjoint material requires a separate test on those additions. [Fixed-reference estimates and escaping curve](upstream-escape-for-polynomial-wall-perturbations.md) · [Dirichlet contact proof](../Schiffer_Ansh/scratchpad/cusp.md)

There is a geometric reason for the filling operation. Inside the symmetric example, take a thin circular band at a radius strictly between the inner node radius \(q\) and the true minimum radius \(b\). Remove a narrow angular sector between two consecutive marked rays and round the two ends inside the same gap. This gives a connected smooth simply connected solid hitting all forced radial segments, with a large central disk left free. Its offset can close the gap and enclose that disk. This illustrates the limitation of the segment and distance tests alone. It constructs no scattering coincidence.
