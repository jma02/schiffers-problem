# Prescribed-wave uniqueness with a rough continuation boundary in the parameter plane

Let \(C\Subset\{|t|<1\}\) be a compact connected set containing zero in its interior, with connected exterior \(\Omega=\mathbb C\setminus C\). Let \(f\) be holomorphic on \(\Omega\), with a simple pole at infinity. Suppose it is regular and injective on and outside \(|t|=1\), mapping this circle to the true sound-soft wall \(\partial D\) of a filled Jordan solid. Write \(\psi\) for the exterior conformal map from \(|s|>1\) to \(\Omega\), normalized at infinity. Make two assumptions.

* No path in \(\Omega\) ending at a point of \(\partial\Omega\) admits holomorphic continuation of \(f\) at its endpoint. This means no holomorphic function on a neighborhood of the endpoint agrees as germs along the final part of such a path.
* For some \(a>0\),
  \[
                 f(\psi(s))=cs+\phi(1/s),\qquad \phi\in H^a(\mathbb D).
  \]
  Rotate the parameter if needed to take \(c>0\).

**Theorem.** Every prescribed single traveling plane at every positive frequency identifies \(D\) against all admissible planar sound-soft rivals with connected exterior.

In particular the second hypothesis holds whenever \(f\) stays bounded near \(C\). Section 5 relaxes it to the Smirnov class. The boundary of \(C\) need not be locally connected. In the intervening region the map \(f\) need not be univalent or even locally univalent. The assumptions concern the continuation of the true chart. They impose no geometric condition on the rival beyond admissibility.

## 1. Two choices of parameter

Use \(A=\log t,\ B\) in the conjugate chart and set \(X(A)=f(e^A),\ Y(B)=\overline{X(\bar B)}\). Use also \(A=m(\alpha)=\log\psi(e^\alpha)\) and \(B=m^\#(\beta)\), where \(\Re\alpha,\Re\beta>0\) and the lifts agree with the normalized maps at infinity. The finite log domains for \(A,B\) are simply connected covers. Indeed \(\Omega\) on the sphere with infinity adjoined is simply connected, and winding once about \(C\) generates the fundamental group of its finite part. The same holds for the ring between \(C\) and the unit circle. The two real quadratures continue on the product of the covers by the [strip and rectangle construction, §6](every-outer-level-of-a-nowhere-analytic-solid.md), with estimates on compact subdomains only. This requires no limiting edge values. In particular
\[
 U_{AB}=-pX'(A)Y'(B)U,\quad p=k^2/4,\qquad
                U(A,-A)=0\quad(\Re A\le0).
 \tag{1}
\]
The sum of the two integral sheet numbers multiplies the same entire Bessel period as on the true exterior. The real lift is single valued. The physical graph and the real slice of these coordinates are related by \(B=\bar A,\ \beta=\bar\alpha\).

We detail the growth estimates because a straight path in the \(\alpha\)-plane need not have bounded length in the \(A\)-plane. Fix \(b>0\) large enough that \(\Re\alpha\ge b\) maps well outside the unit circle. For \(0<\Re\alpha<b\) define
\[
 \ell(\alpha)=\int_{\Re\alpha}^b |m'(x+i\Im\alpha)|\,dx,\qquad
 M(\alpha)=1+\sup_{x\ge\Re\alpha}|\phi(e^{-x-i\Im\alpha})|.
\]
There are periodic positive harmonic majorants \(S,R\ge1\) of \(\ell^2,M^a\) respectively. For \(M\) use the radial Hardy maximal inequality, followed by Poisson majorization for each fixed dilation. For \(\ell\), the integral of \(|m'|^2\) over one period of \(0<x<b\) is finite by the area formula for \(\psi\), since the image is bounded and avoids a disk about zero. Here is a direct harmonic majorization. Write \(m(\alpha)=\alpha+m_0(e^{-\alpha})\), \(m_0\) holomorphic in the disk. The function
\[
        V(\alpha)=\int_0^b |m'(\alpha+x)|^2\,dx
\]
has a positive harmonic majorant, by integrating the Poisson majorants of the individual translates, which extend to the circle for \(x>0\). Their boundary integrals are integrable in \(x\) by the preceding area bound. Now \(\ell^2\le b V\). Set \(\ell=0\) to the right of \(b\). Use reflected majorants for \(\beta\). In particular finite limits of \(\alpha,\beta\) at almost every disk angle give finite limits of \(A,B\) there too, in the following precise sense. The real part of \(m(\alpha)-\alpha\) is bounded on the whole half-plane by comparison at infinity and the inner and outer bounds for \(|\psi|\) on the collar. Hence its composition with any holomorphic disk in that half-plane has finite angular limits almost everywhere. At \(\Re\alpha\to0\), a finite limiting \(t\) belongs to \(\partial\Omega\) by continuity of the inverse in the interior.

## 2. Transport along a possibly winding path

Take an \(\alpha\)-segment as in \(\ell\), reducing the initial imaginary part modulo periods. Near the edge, \(\Re A<0\) uniformly, since \(C\) is strictly inside the unit disk and \(\psi^{-1}\) maps compact interior sets to compact interior sets. Start the segment at a fixed sufficiently small positive height \(\Re\alpha=b_0\) with this property. Initial values over one period belong to compact charts. Write \(M=M(\alpha)\), \(\ell=\ell(\alpha)\) at the terminal point. On the segment \(|X|\le C_0M\). Put \(d=-A,\ g=Y(d)\), so \(d\) lies on the true exterior side in a fixed positive range of real parts. The derivative \(Y'(d)\) is bounded above and bounded away from zero. Both the variation of \(g\) and the length of the path in \(d\) are at most \(C_0\ell\).

As in the [bounded-chart argument](bounded-natural-boundary.md), set
\[
 F=U_B,\quad J_d h=Y'(B)\int_d^B h(s)\,ds,\qquad Q=e^{pXJ_d}F .
\]
These operators can be evaluated on any compact joining paths in the \(B\)-cover. In fact
\[
 J_d^n h=Y'(B)\int_d^B
            \frac{(Y(B)-Y(s))^{n-1}}{(n-1)!}h(s)\,ds\quad (n\ge1).
\]
By cancellation of the \(X'\) terms and differentiation of the lower limit,
\[
 \frac{\partial Q(A,B)}{\partial A}
     =p X(A)Y'(B)K\big(pX(A)(Y(B)-g(A))\big)F(A,d),\qquad
 K(x)=\sum_{j\ge0}\frac{x^j}{j!(j+1)!}.
 \tag{2}
\]
One has \(Q(A,d)=F(A,d)\) and \(|K(x)|\le e^{2\sqrt{|x|}}\). Both facts hold on all the lifts.

Parametrize the segment in \(A\) by length \(u\), and let \(q(u)=|F(A(u),d(u))|\). Integrate (2) with terminal evaluation \(B=d(u)\) held fixed. The initial \(Q\) at all these evaluations costs at most \(C(1+\ell)^2\). Indeed on that fixed exterior band the initial \(F\) grows at most linearly with the sheet number by the Bessel period, and the primitive formula costs one more path length, with bounded projected coordinates and bounded initial \(X\). Since \(|g(u)-g(v)|\le C(u-v)\) for \(v\le u\),
\[
 q(u)\le C(1+\ell)^2+
              CM\int_0^u e^{C\sqrt{M(u-v)}}q(v)\,dv .
\]
Use \(C\sqrt{M(u-v)}\le C'+M(u-v)\), multiply by \(e^{-Mu}\), and apply Gronwall. Thus \(q\le C(1+\ell)^2 e^{CM\ell}\). Substitution back into (2), followed by \(F=e^{-pXJ_d}Q,\ U=\int_d^B F\), bounds the log of the norm of \(U,F\) on each fixed compact free \(B\)-patch by \(C(1+M)(1+\ell)^2\). For the primitives join \(d\) back along its path to the initial point and then use a fixed compact family of paths. The projected \(Y\) stays bounded there. The same estimate applies to interior derivatives. Initial or terminal shifts by arbitrary integral periods add the explicit Bessel periods.

For clarity, the corresponding estimate on the far right in the other variable applies to the **scattered** part. On bounded argument ranges with \(\Re\beta\) large, let \(I=e^{a_1 X+d_1 Y}\), \(a_1d_1=-p\), be the incident of either scalar combination \(U_1\pm iU_2\). For the scalar \(Q\) at the initial \(A\) the leading term is \(d_1Y'e^{d_1Y}\), with error bounded by \(C(1+|Y'|)e^{C\sqrt{1+|Y|}}\). To verify the initial statement, use the bounded-chart exponential primitive identity at this compact family of initial points. The initial \(F\) there has the incident derivative plus an error of the indicated order. Indeed for the scattered part, propagate on a fixed compact \(A\)-path from the physical rim by the rectangle formula, with variation of \(Y\) to the distant \(B\) at most \(C(1+|Y|)\). Differentiation in \(B\) is allowed by a fixed-radius Cauchy estimate. The incident derivative factor cancels since \(a_1+p/d_1=0\).

Along the inner segment (2) adds only a term of log size at most
\[
                 C(1+M)(1+\ell)^2 + C\sqrt{M(1+|Y|)}
                      +\log(2+|Y'|).
\]
To undo the gauge, join \(d\) as above and then extend horizontally in \(B\) into the true exterior to the distant endpoint, with a fixed connecting path. On the compact projected part the previous bounded-coordinate estimates apply. On the far part the primitive formula, summed over \(n\), costs a polynomial in \(1+M+\ell+|Y|\) times \(e^{C\sqrt{M(1+|Y|)}}\), since the maximal projected modulus is \(O(1+|Y|)\). On the leading exponential the exact Taylor subtraction in [§1 of the bounded-chart proof](bounded-natural-boundary.md) restores the incident derivative with the same error bound, allowing a further factor \(e^{CM}\) from the bounded starting \(Y(d)\) and the exponential coefficient. Integrating \(F\) restores the incident itself up to an error of this class.

Consequently for \(h=\Re\alpha,\ j=\Re\beta\) with at least one sufficiently large, the two scattered terms obey
\[
 \log^+(|W|+|\widetilde W|)\le
 C\big(2+|\alpha|+|\beta|+R(\alpha)+S(\alpha)+
             R^\#(\beta)+S^\#(\beta)\big)^N e^{(h+j)/2}
 \tag{3}
\]
for some finite \(N\). The intermediate compact ranges use fixed compact paths. If both heights are large use the true layer. Reduction of the imaginary parts of \(\alpha,\beta\) costs only the linear integer factor times the Bessel layer of log size \(O(\sqrt{(1+|X|)(1+|Y|)})\). This proves (3) on all lifts.

## 3. Single-edge exits and the possibility of a fold

Normalize a joint-zero component carrying a real arc of either of the following types in the parameter plane.

* \(|t|>1\).
* \(|t|<1,\ f(t)\in D^\circ\).

Use the universal disk, with \(h,j\) as above. At almost every angle the four log variables have finite angular limits and at least one of \(h,j\) tends to zero. The second assertion is the local properness argument in the [Green-function proof](green-heights-and-arbitrary-planar-walls.md).

Consider a positive-measure set of exits with \(h_b=0,\ j_b>0\). Since the composed positive harmonic functions \(R,S\) have finite angular limits almost everywhere, \(M,\ell\) stay bounded in nontangential approaches there. The compact free-patch estimate above thus gives angular limits of \(U(A,\cdot)\) and its interior jets locally uniformly on that patch almost everywhere on this set. For details take bounded fixed-depth cones over compact subsets as in [the bounded-chart proof, §3](bounded-natural-boundary.md), use the local angular Fatou theorem on a countable dense evaluation set and apply normal compactness on smaller patches. The same reasoning gives limits for \(X(A)\). The primary graph at \(Y(-A)\) is in a free chart, since \(e^{-A}\) is strictly exterior. As in that proof the two-track ODE with the first graph given by \(Y(-A)\) continues \(X\) along an approach at almost every such endpoint unless
\[
                           Y(B)=Y(-A)
 \tag{4}
\]
identically on the selected patch. Indeed a local solution through the limiting state agrees along the tail by the local flow, which only needs convergence. The \(A\)-path may have infinite length. Such continuation contradicts the first hypothesis.

Here (4) would continue throughout the disk with \(-A\) in the \(B\) log domain everywhere. Otherwise a path out of its component, chosen to miss the discrete critical points of \(A\), would at the first exit give a holomorphic continuation of \(Y\) along the path \(-A\) using \(Y(B)\) in the local \(A\)-coordinate. This contradicts the no-access hypothesis. Reflection on the real arc now gives also \(X(A)=X(-B)\) everywhere. The second type of real arc is impossible, since \(X(-B)\) is then strictly exterior. For the first type, both \(\Re A,\Re B\) start positive. At almost every disk angle at least one ends strictly negative, because the rim surrounds \(C\) strictly. At the first crossing of zero on a path from the real arc, one log variable has real part zero and the other nonnegative. Exterior injectivity applied to (4) or its reflection then forces \(B=-A\) modulo periods there. Local injectivity across the true rim gives this identity on a neighborhood, impossible for the original exterior arc by continuation. This excludes the fold. Exchange variables to exclude the opposite exit.

Thus \(h,j\) both have zero boundary values almost everywhere. Apply the [quadratic difference barrier](green-heights-and-arbitrary-planar-walls.md) using (3) and \(X=ce^\alpha+O(M)\) and the reflected estimate. In the barrier take the sum of \(\log|1+z|\) for \(z=\alpha,\beta\) and the holomorphic completions of the four positive harmonic majorants. This sum has absolutely continuous boundary measure and controls the logarithm of the polynomial in (3). Hence \(h=j\) on the disk. The real parameter arc lies on one fixed \(\psi\)-radius by holomorphy of \(\alpha-\beta\). Vanishing continues along that radius to physical infinity, impossible.

## 4. Completion for arbitrary rivals

Exterior last exit and same-sided contact leave only a strictly buried rival \(K\). As in the [bounded case](bounded-natural-boundary.md), the second arc exclusion gives \(f(\Omega)\subset E_K\) by first contact along regular parameter paths. On the \(\alpha\) rim, \(f\circ\psi\) has finite angular limits almost everywhere. If they lie in \(E_K\) on a positive-measure set, use the primary identity of the \(K\) field on the two free charts \(X(A),Y(-A)\). On a positive-measure family of cones with fixed lifts, its first derivative in the \(X\)-coordinate for a nonzero scalar quadrature is nonzero at some endpoint by boundary uniqueness and noncharacteristic Cauchy uniqueness. Implicit inversion continues \(X\) along the approach, impossible.

Thus almost all limits are on \(\partial K\). The Hardy tail is bounded by Poisson majorization from its essentially bounded boundary values. Now \(g_K(f(\psi(s)))=\log|s|\) by bounded harmonic uniqueness for the difference. This gives a proper degree-one exterior map \(f\circ\psi\) onto \(E_K\), so \(K\) is a Jordan solid. If it has no analytic wall arc the [nowhere-analytic theorem](green-heights-and-arbitrary-planar-walls.md) concludes the proof.

Otherwise choose an analytic open arc of \(\partial K\). Its preimage under the regular exterior map \(f\circ\psi\) has positive length. On this arc the primary identity again has a holomorphic field chart through the first coordinate. Indeed analytic Dirichlet regularity extends the physical \(K\) field across the arc and hence to a local product near the diagonal. To extend at the remote free second coordinate as well, propagate by the characteristic rectangle along a compact path in the second cover from this local patch, using a fixed free first coordinate for the second trace. At each chosen approach the lift near the first endpoint comes from the physical germ by the real diagonal, then such a second-coordinate continuation. Equivalently take both characteristic lifts by \(f\circ\psi\), which is now the exterior isomorphism; the real conjugate pairing specifies the physical branch. Localize to a subfamily with fixed charts and lifts as before. Implicit inversion at a noncritical endpoint again continues \(X\) along an access, a contradiction.

## 5. The same conclusion for Smirnov tails

It suffices that \(\log^+|\phi|\) have a Poisson majorant with integrable density. Keep \(M,\ell,S\) as in §1. Use \(M\) itself in place of \(R\) in (3), since §2 only used a bound on the terminal radial maximum and a fixed polynomial in that bound. In the compact estimates and on the lifted disk, \(M\) is nontangentially bounded almost everywhere by the [maximal function argument for Smirnov charts, §1](hardy-natural-boundary.md). The angular limit and continuation arguments of §3 therefore still apply.

For the last step of §3 let \(D_0\) be the expression in parentheses in (3) with this replacement and its reflection. For every large \(l\) there is a positive harmonic \(p_l\) on the covering disk which is at least one on \(\log D_0\ge l\) and is \(o(1/l)\) at each fixed disk point. For \(M,M^\#\) use the cited maximal function argument at threshold \(l/2\). For \(S,S^\#\) use \(\log|1+\mathcal S|\) with \(\Re\mathcal S=S\), and the reflected analogue. These functions have absolutely continuous representing measures on the covering disk by the bounded imaginary parts of the analytic logarithms. If such a positive harmonic function has density \(q\), use \((4/l)\mathcal P[(q-l/4)_+]\) on its superlevel set at height \(l/2\). The log variables use the same construction. The sum of these functions has the required properties. The [two subharmonic truncations, §4](hardy-natural-boundary.md) now give \(h=j\) directly with (3), using the coordinates \(\alpha,\beta\). Finally §4 here only uses the Hardy assumption to obtain angular limits and boundedness from essentially bounded radial data. Both hold for Smirnov functions, as detailed in [§5 there](hardy-natural-boundary.md).

The argument uses a genuine barrier to continuation at the inner end. It does not treat a cut introduced solely to select one sheet of a multivalued map, isolated poles, or arbitrary obstacles in higher dimensions.
