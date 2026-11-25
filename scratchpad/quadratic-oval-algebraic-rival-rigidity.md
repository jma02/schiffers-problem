# One algebraic wall arc determines a connected rival of the quadratic oval

Fix \(K>4\) and let the true planar sound-soft obstacle be the image of the unit disk under \(f(t)=t+t^2/K\). Measure the full complex far field for one prescribed traveling plane wave at any positive wavenumber. Every real-algebraic arc on the boundary of a bounded \(C^2\) sound-soft rival with connected exterior forces that boundary component to equal the entire true oval, even if there are other boundary components of arbitrary geometry. The measurement identifies the obstacle among connected rivals with one algebraic boundary arc, and among rivals for which every boundary component has such an arc. In particular it identifies the obstacle among all bounded \(C^2\) semialgebraic rivals with connected exterior. Rigid motions and positive dilations of the true oval give the same conclusions in the transformed coordinates.

## The marked sequence

Write \(z=x+iy, w=x-iy\) for the independent characteristic coordinates, and put

\[
 p=(-K+\sqrt{K^2-4})/2,\quad \lambda=p^2\in(0,1),\quad
 q=(t-p)/(t-1/p),\quad c_*=-1/K .
\]

As a function of \(q\), the measured physical coordinate is

\[
 H(q)=c_*+Bq/(1-q)^2,\qquad B=(p-1/p)^2/K>0.
\]

Indeed \(f(t)-c_*=(t-p)(t-1/p)/K\). The involution \(t\mapsto-K-t\) sends \(q\) to \(1/q\). The measured finite marks are \(x_j=H(\lambda^j)\), \(j=1,2,\ldots\), with \(x_1=0\) and \(x_j\to c_*\). The unit wall becomes \(H(|q|=\sqrt\lambda)\). Let \(c_b=f(-K/2)=-K/4\) be the remaining finite critical value of the projection. We use the following consequences of the [all-sheet characteristic continuation and interior-mark theorem](quadratic-oval-unrestricted-rival-marks.md).

* For either characteristic variable, the two signed scattered traces at a fixed opposite coordinate continue along all paths off \(M=\{x_j:j\ge1\}\cup\{c_*,c_b\}\). At each \(x_j\) at least one sign has positive order-two upper type on any reached full turn. This follows in the physical variable because both preimages of \(x_j\) under \(f\) are regular. At infinity all continued scattered traces have zero exponential type in physical radius on each fixed turn.
* All \(x_j\) lie strictly inside every rival solid. At any rival wall point outside \(\{c_*,c_b\}\) the physical total extends as a real-analytic Helmholtz solution across the wall. The second exceptional point is immaterial below.

## What the algebraic curve does to the marked sequence

Take a real-algebraic subarc and an irreducible complex algebraic plane curve containing an open regular subarc. Let \(X\) be its compact normalization and retain \(z,w\) for its meromorphic coordinates. Both are nonconstant since the subarc lies in \(w=\bar z\). Its physical zero identities for both signed totals give zero germs on \(X\) at an ordinary seed outside \(M\). To obtain these native germs, continue from the common far exterior along a physical path in the rival fluid avoiding \(M\), and use regular continuation through the seed. Continue the two germs along any path in \(X\) on which \(z,w\) avoid \(M\cup\{\infty\}\). Such paths reach a punctured sector at every isolated preimage of the deleted set. Indeed the deleted set is closed and countable, and the complement of a closed countable set in a connected Riemann surface is path connected. In a coordinate disk one can connect points by two line segments with a generic intermediate vertex, then concatenate along a finite chain of disks.

**Fiber constraint.** If \(z(P)=x_j\), then \(w(P)\in M\cup\{\infty\}\). The same assertion holds with the variables exchanged. For suppose \(w(P)\) is finite and regular for the scattered characteristic traces. Start from a punctured neighborhood of \(P\) containing no other deleted point. The opposite trace \(G(w)\) has a regular germ at \(w(P)\) on the reached determination. On the continued zero graph the characteristic integral formula gives the unknown trace \(F(z)\) as a bounded forcing plus an integral of \(F\) on the terminal path. All coordinates, kernels, fixed-prefix integrals and \(G\) are bounded there. On a Puiseux lift of a radial terminal \(z\)-segment the coordinates have finite variation, so bounded-kernel Volterra iteration bounds \(F\) to the endpoint. This works for each sign on a full turn: a compact initial arc supplies uniform constants as the terminal rays run through one turn, lifted on \(X\). It contradicts the positive all-sheet type at \(x_j\). This proof only needs regularity of the trace in the opposite variable, so finite branch points of the projection \(w:X\to\mathbb P^1\) cause no difficulty.

Fix any point \(P_*\) above \(z=c_*\). After deleting finitely many \(j\), every point above \(z=x_j\) has \(w=x_n\) for some \(n\). Indeed the fibers of \(w\) above \(c_b,c_*,\infty\) are finite. On any local inverse branch at \(P_*\) the resulting labels \(n_j\) tend to infinity: each finite set of labels has a finite preimage. Thus \(w(P_*)=c_*\). Near these finite coordinates use \(q=H^{-1}(z), v=H^{-1}(w)\), taking the inverses at zero, where \(H'(0)=B\ne0\). A local branch has a convergent Puiseux expansion \(v=\gamma q^h(1+o(1))\) with \(h>0\) rational. Choose a branch along positive \(q\downarrow0\). Exactly \(v(\lambda^j)=\lambda^{n_j}\), so \(\gamma>0\), and

\[
 n_j-hj\longrightarrow \log(\gamma)/\log(\lambda).
\]

The integer differences \(n_{j+1}-n_j\) tend to \(h\), which must be a positive integer. Apply the exchanged fiber constraint to an inverse branch through the same point. Its Puiseux exponent is \(1/h\); the same argument makes it a positive integer. Hence \(h=1\) and \(n_j=j+L\) eventually, for one integer \(L\). The identity theorem in a local uniformizer gives \(v=\lambda^L q\) identically on the branch. The irreducible curve is therefore the closure of the entire rational parametrization

\[
                  z=H(q),\qquad w=H(\lambda^Lq).
\]

To justify the last step directly, substitute this rational pair into any defining irreducible polynomial. Its vanishing on the open local branch makes the result identically zero. The image closure is an irreducible curve, so it is the given curve. Replacing \(q\) by \(1/q\) identifies the same curves for \(L\) and \(-L\).

## Which real arcs survive

The case \(L=0\) gives \(w=z\), the physical real axis. A physical zero arc of this line would imply odd reflection of the total field. The identity \(U(z,w)+U(w,z)=0\) holds locally on the reflected germs by Cauchy uniqueness, since the sum and its normal derivative vanish on the line. Continue one coordinate to infinity while fixing the other at a common regular anchor. Both scattered terms have zero exponential type on the continued turns. The two incident terms have exponents \(ik\bar d/2,ikd/2\) in the growing coordinate, where \(d=d_x+id_y\). If these differ, on an open set of ray directions one has strictly greater positive growth than the other. If they coincide, \(d\) is real and the incident terms are identical. In either case the sum cannot have zero exponential type. Thus no such line arc occurs.

For \(L\ne0\), the identity \(H(u)=H(v)\) forces \(v=u\) or \(v=1/u\) on the sphere. The real slice \(H(\lambda^Lq)=H(\bar q)\) therefore consists, at finite points, of the isolated point \(c_*\) and the oval \(C_L=H(|q|=\lambda^{|L|/2})\). The map \(H\) is injective and conformal on the open unit disk. All these ovals lie in the true closed oval, avoid \(c_*=H(0)\), and avoid \(c_b=H(-1)\) by the same two-preimage description. At any point where the rival boundary meets \(C_L\), the isolated marks \(x_j\) are unavailable because they lie strictly inside the rival solid. The physical total is thus real analytic across that meeting point.

An open common arc must extend around all of \(C_L\). For precision, take the set of points of \(C_L\) where the rival component locally agrees with it. This is open. At an accumulation endpoint the compact rival component meets \(C_L\), and the physical total extends analytically there and vanishes on the nearby \(C_L\) by analytic continuation along that analytic parametrization. A nonzero real part or imaginary part of the total has near a zero of order \(h\ge1\) a leading nonzero homogeneous harmonic polynomial of degree \(h\). Its zero set is a union of analytic branches with distinct tangent lines: in polar coordinates divide by \(r^h\) and use the simple angular zeros of the harmonic polynomial and the analytic implicit function theorem. A \(C^1\) embedded wall agreeing with \(C_L\) up to the point must follow the same tangent branch through it. Thus the set is closed in \(C_L\) as well. The rival component, itself an embedded Jordan curve, equals \(C_L\).

If \(|L|\ge2\), the rightmost point of this oval is \(H(\lambda^{|L|/2})\le H(\lambda)=0\). The assertion follows from the positive Taylor coefficients of \(q/(1-q)^2\) and strict monotonicity on \(0<q<1\). For a connected rival, the direct mark \(x_1=0\) must lie strictly in the solid by the interior-mark theorem, so only \(|L|=1\) is possible. For a rival whose every boundary component contains an algebraic arc, all components are such ovals. Any two distinct levels are nested since \(H\) embeds the open unit disk. Connectedness of the fluid forbids two distinct nested boundary components. There is therefore just one, and \(x_1\) in its strict interior again forces \(|L|=1\). In either class the rival is exactly the true oval.

For a rival with additional boundary components of arbitrary geometry, even \(|L|\) is excluded since \(H(\lambda^{|L|/2})\) would itself be a measured interior mark on the putative wall. The component obtained from the given algebraic arc must then have odd \(|L|\), and there can be at most one such component by nesting. The true exterior itself contains no real-algebraic zero arc, since all curves surviving the fiber and line constraints lie within the true closed solid.

The local argument also tests certain transcendental parametrizations. Suppose a connected Riemann surface carrying a continued common zero arc has a reachable finite-order chart over \(z=c_*\), with \(w\) meromorphic there. Assume throughout the connection that the preimages of \(M\cup\{\infty\}\) in both coordinates form a relatively closed countable set; this holds for nonconstant meromorphic coordinates on the full connected surface. The same local fiber constraint, used in both directions near the chart, implies \(w(P_*)=c_*\) and forces \(v=\lambda^Lq\). Indeed on any fixed small chart, finitely many points map to any one specified value, and a meromorphic coordinate has a unique limit at the center. Thus that wall germ already lies on one of the rational curves above.

## The first correction at an isolated mark excludes every smaller odd level

Use the ordinary outgoing total and put \(a=ik\bar d/2,\ b=ikd/2\), so \(ab=-k^2/4\). For an integer \(j\ge1\) set

\[
 Z_j(s)=H(\lambda^j(1+s)),\qquad Y(s)=H(1+s)=B/s^2+B/s+c_* .
\]

The \(j\)-th candidate curve has the graph \((Z_j(s),Y(s))\). The true curve contains this graph for \(j=1\), and contains every successive finite pair \((Z_j(s),Z_{j-1}(s))\) and its transpose for \(j\ge2\). These identities refer to reached determinations, which can vary with the pair. The rational parametrizations give access along paths avoiding the countable characteristic exceptions. On any ray of \(s\) with \(\operatorname{Re}(bB/s^2)>c/|s|^2\), write \(\omega=|\exp(bY(s))|\). A change of determination of a scattered trace at \(Z_j(s)\) contributes \(o(|s|^N\omega)\) for every fixed \(N\), by the zero-type loop increment theorem and \(Z_j'(0)\ne0\). At \(Y(s)\) every scattered characteristic trace satisfies \(\exp(o(|Y(s)|))\) as an upper bound on bounded argument turns. The physical bound on the native sheet is \(\exp(O(\sqrt{|Y(s)|}))\), and every sheet difference has zero type at infinity in this physical variable. These two facts permit independent choices of reached graphs and fixed common anchors.

Suppose the graph \((Z(s),Y(s))\) is a signed outgoing total zero on one reached determination, with \(Z=Z_j\). Let \(F\) denote the outgoing scattered trace in the first coordinate at a fixed opposite anchor \(w_0\). On a fixed growing ray,

\[
 F(Z(s))=-\exp(aZ(s)+bY(s))
              \left(1+\tfrac12aZ'(0)s+O(|s|^2)\right).             \tag{1}
\]

Here are details of the first correction. In the characteristic identity evaluated at this graph the only terms which are not \(o(|s|^N\omega)\) are \(F(Z(s))\) and its terminal integral against \((Y(s)-w_0)J'((Z(s)-Z(u))(Y(s)-w_0))\,dZ(u)\), where \(J(v)=\sum (abv)^n/(n!)^2\). The other terms use fixed compact path prefixes or an opposite trace of arbitrarily small type along the remote path \(Y(u)\), multiplied by at most a polynomial times \(\exp(C/|s|)\). The remote path has bounded argument variation and length \(O(|s|^{-2})\). In particular their estimate holds on nonnative determinations.

The weighted integral norm is \(O(|s|)\) by the substitution \(|u|-|s|=|s|^3 v\) on the growing ray, exactly as in the [characteristic pole estimate](measured-schwarz-pole.md). Thus \(F(Z(u))=-e^{aZ(u)+bY(u)}(1+O(|u|))\). In its integral the replacement of \(F\) by \(-e^{aZ+bY}\) costs \(O(|s|^2\omega)\). Replacing \(J'\) by \(J'(0)=ab\) costs the same: on the near part \(|(Z(s)-Z(u))(Y(s)-w_0)|\le C|s|v\), and the Taylor remainder is bounded by \(C|s|v\,e^{C\sqrt{|s|v}}\) against an exponentially decaying weight in \(v\). On \(|u|\ge2|s|\) the exponentially small weight gain absorbs the whole kernel. With \(\Phi=aZ+bY\), integration by parts on the ray now gives

\[
 \int_{s_0}^s e^{\Phi(u)}Z'(u)\,du
 =e^{\Phi(s)}Z'(s)/\Phi'(s)+O(|s|^5\omega).
\]

Indeed \(Z'/\Phi'=O(s^3)\), its derivative is \(O(s^2)\), and the weighted end has length \(O(|s|^3)\). In the identity \(F+\int F=-e^\Phi+\text{negligible}\), the resulting relative kernel correction is \(ab(Y-w_0)Z'/\Phi'=-a Z'(0)s/2+O(s^2)\). This proves (1).

On a successive **finite** pair both characteristic kernels are bounded. If one reached opposite trace has size \(O(\omega)\), the zero graph gives the other as its negative plus \(O(|s|^3\omega)\). Indeed each bounded-kernel terminal integral has weighted norm \(O(|s|^3)\); absorb the unknown integral first, and then insert the bound into the identity. The compact prefixes and plane term are bounded. Apply these relations alternating the two coordinates from the true primary graph at \(Z_1\) to \(Z_j\). For odd \(j\) there are an even number of sign changes, returning to the first characteristic. Thus, on every reached first-variable sheet,

\[
 F(Z_j(s))=-e^{bY(s)+aZ_1(0)}
              \left(1+\tfrac32a Z_1'(0)s+O(|s|^2)\right).
\]

If the \(j\)-th level has a physical zero arc, its own graph \((Z_j,Y)\) gives by (1) this same formula with \(Z_1\) replaced by \(Z_j\). Equality of the constant terms after division by \(-e^{bY}\) makes their common constant nonzero, so equality of the linear coefficients forces \(Z_1'(0)=Z_j'(0)\). But

\[
 Z_j'(0)=B\,\frac{\lambda^j(1+\lambda^j)}{(1-\lambda^j)^3}
\]

is strictly decreasing with \(j\). Hence \(j=1\). Together with the interior-mark exclusion for the even levels, this proves that **any one algebraic arc of an arbitrary rival recovers the whole true boundary as a component**. Additional unrestricted components would have to carry exclusively nonalgebraic wall arcs in the true exterior.
