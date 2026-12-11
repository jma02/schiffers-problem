# One prescribed plane identifies a planar wall with a bounded natural boundary of its exterior map

Let the true obstacle \(D\) be the filled analytic Jordan oval with normalized exterior chart \(f\) on \(|t|>R\), regular across \(|t|=R\), \(f(t)=ct+O(1)\) at infinity, \(c>0\). By rescaling the parameter write \(R=e^L>1\). Assume that

* \(f\) continues holomorphically to \(|t|>1\) and is bounded on \(1<|t|\le R\),
* no point of \(|t|=1\) admits holomorphic continuation of this function across the circle.

**Theorem.** At any \(k>0\) and any prescribed direction, one full complex far-field column identifies \(D\) against every bounded admissible planar sound-soft obstacle with connected exterior. The competing solid can have several components.

There is no regularity, continuity, area or univalence requirement at the inner end. In particular the continued map may overlap itself, have infinitely many critical points, or fail to have continuous boundary values. This extends the [inner level argument](every-outer-level-of-a-nowhere-analytic-solid.md) in the circular parameter case. The natural boundary assumption remains substantial.

## 1. Continuation and estimates independent of the inner derivative

Use \(A=\log t\), \(X(A)=f(e^A)\), \(Y(B)=\overline{X(\bar B)}\), and \(p=k^2/4\). Denote by \(U=(U_1,U_2)\) the two real quadratures in independent log coordinates, so that the physical characteristics are \(z=X(A)\), \(w=Y(B)\). The [strip and rectangle construction, §1](every-outer-level-of-a-nowhere-analytic-solid.md) gives a joint holomorphic continuation on \(\Re A,\Re B>0\) with
\[
 U_{AB}=-p X'Y'U,\qquad U(A,2L-A)=0\quad(0<\Re A<2L).
 \tag{1}
\]
Indeed apply that construction with each strictly positive inner cutoff. It needs no inverse below the true rim. The real slice \(B=\bar A\) is single valued in \(t\). Shifting \(A\) or \(B\) by \(2\pi i\) adds the same vector of entire Bessel potentials in \(X,Y\), by the exterior layer and analytic continuation. The shifted tracks \(B=2L-A+2\pi i j\), \(j\ne0\), cannot be zero tracks by the nonzero far-field pairing in that same proof.

On bounded imaginary intervals, with \(0<\Re A\le L\), the family \(U(A,\cdot)\) is bounded on every compact subset of the open \(B\) half-plane. The key is to eliminate the potentially unbounded coefficient \(X'\). Write
\[
 b=2L-A,\qquad F(A,B)=U_B(A,B),\quad
 (J_b h)(B)=Y'(B)\int_b^B h(s)\,ds,\qquad
 Q=\exp(pX J_b)F .
\]
Use bounded holomorphic functions on a bounded convex patch with compact closure in the half-plane, containing the compact set and the moving base \(b\) in its interior. Then
\[
 U(A,B)=\int_b^B F(A,s)\,ds,\qquad
 F_A=-pX'J_bF,\qquad
 Q_A=b'\big(\partial_b\exp(pX J_b)\big)\exp(-pX J_b)Q .
 \tag{2}
\]
The derivative in the last formula holds \(X\) fixed. All operator coefficients in this last equation are bounded, since \(X\) is bounded and \(b\) ranges in a compact interior set. Gronwall on horizontal segments from \(\Re A=L\) bounds \(Q,F,U\). In particular \(Q\) has a continuous limit at the edge in this norm. This also bounds any fixed interior jets in \(B\).

We record the large-coordinate version needed for the singular-measure argument. For each of \(U_1\pm iU_2\), denoting its incident term by \(I=\exp(aX+dY)\), \(ad=-p\), the scattered remainder satisfies
\[
 |U_1\pm iU_2-I|\ \le\ C\exp\!\left(C e^{(\Re A+\Re B)/2}\right)
 \quad\text{if }\max(\Re A,\Re B)\ge L,
 \tag{3}
\]
on fixed bounded argument ranges. When both coordinates are exterior use the physical single layer with the integrable wall logarithm. It remains to check \(\Re A\le L\) and \(B\) far to the right. Use the moving \(b\) in (2) to remove \(X'\). For \(n\ge1\),
\[
 J_b^n h=Y'(B)\int_b^B
       \frac{(Y(B)-Y(s))^{n-1}}{(n-1)!}h(s)\,ds .
\]
Consequently on the long \(B\)-patch, \(Q_A\) in (2) is bounded by
\(C(1+|Y'(B)|)\exp(C\sqrt{1+|Y(B)|})\), because differentiating the lower endpoint brings down only \(F(A,b)\), already bounded. These identities may be used on successively larger patches, since the indicated integrals are path independent. The physical initial value at \(\Re A=L\) satisfies
\[
 F=dY'\exp(aX+dY)+O\big((1+|Y'|)\exp(C\sqrt{1+|Y|})\big)
\]
at large \(B\), by the exterior layer or Cauchy estimates. On paths from \(b\) of bounded initial length followed by horizontal segments to the right, the variation of \(Y\) up to \(B\) is \(O(1+|Y(B)|)\), and the path in the \(B\)-chart has length \(O(1+\Re B)\). The factorials in the primitive formula show that \(\exp(hJ_b)\) preserves the stated error class for bounded \(h\). Also
\[
 \exp(hJ_b)(Y'e^{dY})=Y'e^{dY+h/d}
        +O\big((1+|Y'|)\exp(C\sqrt{1+|Y|})\big).
\]
Indeed the \(n\)-fold primitive of the exponential subtracts the Taylor polynomial through degree \(n-1\) at \(Y(b)\) before multiplication by \(d^{-n}\). The sum of these polynomial errors is bounded using
\(\sum_{n>j}|h/d|^n/n!\le C^{j+1}/(j+1)!\).
Thus the leading exponential in \(Q\) at \(\Re A=L\) is \(dY'e^{dY}\), since \(a+p/d=0\). Integrate \(Q_A\) horizontally, undo the exponential operator and integrate \(F\) from \(b\). This proves (3). The other case follows by exchange. The bound at arbitrary log lifts costs the additional factor \(C(1+|A|+|B|)\) by the Bessel periods.

## 2. A nonprimary zero curve and coincident projections

Consider a real analytic arc of joint zeros on the real parameter slice, either in \(\Re A>L\), or in \(0<\Re A<L\) **projecting inside \(D^\circ\)**. We will exclude both types. Take its complex curve component in the product of the two right half-planes, normalize and pass to the universal covering disk. Both projections \(A,B\) are nonconstant. Write \(H=\Re A,J=\Re B\). Their finite angular limits exist almost everywhere, as do those of \(A,B\), by the Cayley transform. At least one of \(H_b,J_b\) is zero almost everywhere by [local properness and covering charts](green-heights-and-arbitrary-planar-walls.md). Conjugate exchange \((A,B)\mapsto(\bar B,\bar A)\) preserves the component by the original real arc.

On no open piece where \(H<2L\) can we have the identity
\[
                       Y(B)=Y(2L-A).                       \tag{4}
\]
Otherwise on the connected piece of \(H<2L\) supporting it, any ordinary crossing of the level \(H=2L\) would extend \(Y\) through its natural boundary, using \(A\) as local coordinate. If there were a point outside this piece, there would be such a crossing, since the level arcs of a nonconstant harmonic function have only isolated critical points, bypassable by paths in the disk. Thus \(H<2L\) everywhere, and conjugate exchange gives \(J<2L\) and \(X(A)=X(2L-B)\) everywhere. Now \(H+J\le2L\) by the bounded harmonic maximum principle with almost everywhere boundary limits. This rules out the first type of arc. For the second, \(X(2L-B)\) is strictly exterior to \(D\) on the real arc, contrary to its projected location. This proves the claim even when the map has folds.

## 3. A positive-measure family of single-edge exits would continue the chart

Suppose \(H_b=0,\ J_b>0\) on a set of positive circle measure. Localize to angular approaches with \(A\) near a finite imaginary-axis point, \(B\) near an interior point, and \(Y'(B)\ne0\) at the limit. Discrete forbidden limits have null preimage by boundary uniqueness. The first zero in the \(w\)-coordinate is \(T_1=Y(2L-A)\), the second is \(T_2=Y(B)\). The first stays in a free physical coordinate chart, with \(Y'(2L-A)\ne0\) also at the limit. Work on a fixed bounded simply connected patch in the \(B\) half-plane joining the two small charts and avoiding the discrete zeros of \(Y'\). Its image need not be one-to-one. By (2) the functions \(U_w=F/Y'\) on its closure are uniformly bounded and have angular limits in the uniform norm almost everywhere on this set. Indeed \(X(A)-ce^A\) is bounded holomorphic on the disk, so \(X(A)\) has angular limits there, and \(Q\) is continuous to the edge. Use a slightly larger patch for the same assertion on interior derivatives.

Apply the [two-track differential system](two-free-tracks-force-continuation.md) with independent variable \(X\), initially meromorphically on a small part of the disk avoiding projection critical points. Its nonidentity requirements hold. The two projected tracks are distinct by §2. Each conormal ratio is nonconstant by Cauchy uniqueness on a regular noncharacteristic part of its graph and independence of the traveling quadratures. All scalar determinants, derivatives and moment integrals in that system have angular limits after clearing denominators. Any which are nonidentically zero have nonzero limits almost everywhere on the contact set by angular boundary uniqueness. For precision, one may first restrict to a positive-measure subset where the two endpoints and the approaching variables stay in prescribed charts on fixed truncated Stolz cones. The scalar expressions are holomorphic or meromorphic on the connected chart preimage under consideration. Equivalently, write the integrals on the entire \(B\) half-plane using \(d w=Y'(B)\,dB\), \(U\) itself and endpoint jets. This makes their expressions meromorphic on the connected component of \(H<2L\), even across interior critical points after allowing poles. Locally at a chosen contact direction \(H<2L\) need not hold on a full half-neighborhood. The local boundary uniqueness justification is given below.

Use the system to write
\[
 \frac{d}{dX}(U_w,T_1,T_2)=\mathcal V(U_w,T_1,T_2)
\]
with holomorphic right hand side near a limiting state. Its \(T_1\) component is not identically zero since \(T_1\) is nonconstant. Include its numerator in the same boundary uniqueness test. We may thus solve
\[
 \frac{dX}{dA}=\frac{-Y'(2L-A)}{\mathcal V_{T_1}},\qquad
 \frac{d}{dA}(U_w,T_1,T_2)=\mathcal V\,\frac{dX}{dA}.
 \tag{5}
\]
These are holomorphic equations in the state and \(A\) in a full neighborhood of the limiting point. The physical patches for \(T_j\) are fixed local inverse charts. No derivative estimate on \(X\) occurs. The original state along the approaching radius agrees with the local solution through its limit, even when the projected radius has infinite length. Indeed the local holomorphic flow back to the limiting \(A\)-value is constant along the lifted radius by (5) and the chain rule, and has the limiting state by continuity. Hence \(X\) extends through an imaginary-axis point, a contradiction.

Here are details on local boundary uniqueness in this use of the system. Use a countable collection of endpoint patches and cones. On a positive-measure subset of a short circle interval all the cones of a fixed small depth and aperture have their images in the chosen patches. Take a compact positive-measure subset of their vertices, with interval length small compared with the depth. In a conformal coordinate flattening the disk boundary, truncate the union of cones by a common horizontal line at height \(h\). It is a connected Lipschitz Jordan domain bounded below by a constant times the distance to the compact subset and above by that line, with the interval chosen so its gaps are bridged at height \(h\). All expressions after clearing denominators are bounded holomorphic there, by (2) and fixed interior evaluation. A nonzero one cannot have angular limit zero on a positive-length subset of the vertices. This follows by conformal mapping of the rectifiable Jordan domain, absolute continuity of the boundary map, and the nonzero finite angular derivative almost everywhere of the conformal map on a Lipschitz domain. At density points with boundary tangent the mapped radii approach nontangentially in the original half-plane. Alternatively this is the local Lusin–Privalov boundary uniqueness theorem on a union of cones. This argument permits each of the algebraic cases of the two-track system to be decided on the chosen connected domain. It also excludes a positive-measure set where the two limiting projected points coincide by (4).

The case \(J_b=0,\ H_b>0\) follows by exchange. Hence both positive harmonic functions have zero radial values almost everywhere. When either height dominates the other by a large amount, (3), the bounded remainders \(X-ce^A,Y-ce^B\), and the two reciprocal incident factors give
\[
 |\Im(\bar\delta ce^A+\delta ce^B)|\le
 C\{e^{(H+J)/2}+1+\log(2+|A|+|B|)\},
 \qquad \delta=d_1+i d_2 .
\]
Only \(\max(H,J)\ge L\) is needed here. The [quadratic barrier for the difference](green-heights-and-arbitrary-planar-walls.md) gives \(H=J\). Thus \(A-B\) is constant and purely imaginary. Along the real arc the angle is constant. Vanishing continues on the entire real parameter radius out to infinity, contradicting the traveling asymptotic. This excludes both types of arc.

## 4. A rival missed by the entire inner image

Suppose an admissible solid \(K\) matches the far field. An exposed patch of \(K\) outside \(D\) would yield the first type of arc by Rellich and the analytic nodal structure of a nonzero real quadrature. Thus \(K\subseteq D\), and by [same-sided contact](../scratchpad/contact-audit.md) a distinct rival satisfies \(K\Subset D^\circ\). If \(X\) hits \(K\), approach a first contact along a path from the exterior in the parameter plane avoiding the isolated critical points. Such a regular contact exists by openness of the map and density of the interior of \(K\) in \(K\). On the accessible side the real continued total is the physical \(K\) field composed with \(X\), by continuation. A small regular chart at contact gives the second type of arc, impossible.

Otherwise \(X\) maps the whole half-plane into \(E_K=\mathbb C\setminus K\). If its radial limits on a positive-measure portion of \(\Re A=0\) lie in \(E_K\), use the primary identity
\[
                 \mathcal U_K(X(A),Y(2L-A))=0 ,
\]
on the product covers of \(E_K,E_K^*\), with the lifts supplied by \(X,Y\) from the true rim. It holds by continuation from the common physical field. On a positive-measure subfamily of cones as above these two limits stay in ordinary free patches with fixed lifts. Indeed one may use small simply connected disks and a connected truncated cone union. The first derivative in the first characteristic of the first real quadrature cannot vanish identically along this graph by noncharacteristic Cauchy uniqueness. Its limit is nonzero at some such endpoint by the same boundary uniqueness test. Holomorphic implicit inversion continues \(X\) there, impossible.

Thus almost every radial limit lies on \(\partial K\). With \(g_K\) the exterior Green function, \(g_K(X(A))-\Re A\) is bounded, harmonic, periodic and has radial limits zero almost everywhere. It vanishes identically by bounded harmonic uniqueness on the exterior parameter disk, including the removable point at infinity for the difference. Hence \(f\) maps \(|t|>1\) properly onto \(E_K\), since preimages of compact subsets have modulus bounded away from one and infinity. The degree is one by the unique simple pole at infinity, so \(f\) is univalent and \(K\) is a Jordan solid. Its \(C^2\) boundary cannot have an analytic subarc, since conformal reflection would extend \(f\) there. The [nowhere-analytic theorem](green-heights-and-arbitrary-planar-walls.md) now excludes the match. This finishes the proof.

**Remaining case.** An exterior map may continue through some points of its inner circle of convergence and fail at others. Nothing above makes that circle a full natural boundary. The result also leaves unbounded continuation and general higher-dimensional obstacles untreated.
