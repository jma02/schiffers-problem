# A true ellipse excludes every projectively smooth nonconic algebraic wall arc

Let the true obstacle be any noncircular planar ellipse. Fix one prescribed plane wave at any positive frequency, and fix either the Dirichlet or Neumann condition. **No admissible rival having even one relatively open boundary arc contained in a real irreducible plane algebraic curve of degree at least three with smooth complex projective closure can produce the same far field.** The remainder of the rival can be nonalgebraic, and its size, position, orientation and number of components can be arbitrary. For instance, this excludes every rival with an arc from any translated, rotated and rescaled Fermat quartic \(x^4+y^4=R^4\). Smoothness in the statement includes the complex points at infinity.

## 1. Lift a candidate arc to independent elliptic coordinates

Center and rotate the physical coordinates so the two foci have complex coordinates \(\pm f\), \(f>0\). Set \(z=x+iy,\ w=x-iy\); in complexification these are independent. Write \(J(t)=f(t+t^{-1})/2\), and use \(z=J(t), w=J(s)\). On real space the usual elliptic coordinates are \(t=e^{\mu+i\theta},s=e^{\mu-i\theta}\). Call an inverse root at infinity outer if it tends to infinity rather than zero.

Both the physical total field and its scattered part \(W\) extend to entire functions of \(T=\log t,S=\log s\) jointly. To check the complex-variable upgrade of [the ellipse continuation proof](phase-ellipses.md), set \(\mu=(T+S)/2,\theta=(T-S)/(2i)\). There the angular Cauchy coefficients decay faster than \(e^{-b\sqrt{\lambda_j}}\) for every \(b>0\). The separated radial and angular ODEs have entire coefficients. On each compact complex \(\mu\)- or \(\theta\)-set, the first-order system with its derivative component divided by \(\sqrt{\lambda_j}\) costs at most \(Ce^{C\sqrt{\lambda_j}}\) along bounded paths from real initial data. The angular initial data grow at most polynomially from the fixed real-axis bounds. Thus the separated series is normally convergent on every complex compact, also with its first derivatives. The scattered field satisfies
\[
 4W_{ts}=-k^2 J'(t)J'(s)W
\]
locally in the \(t,s\) coordinates, including critical points by holomorphic continuation.

Suppose a rival shares the data. From the common exterior near infinity follow a real path in the rival's connected exterior to the exterior side of a small open piece of the selected arc, avoiding the two foci. The ellipse field has analytic continuation on its real cover along this path, consisting locally of one elliptic-coordinate branch. It equals the rival solution there by continuation. At a nonfocal point the branch extends analytically across the arc, giving the zero trace or the zero normal derivative. Remove any exceptional point where a convenient coordinate fails and complexify. Let \(C\) be the normalized complex curve of the arc. The true trace then vanishes identically by analytic continuation on the **particular connected component** of the algebraic cover
\[
 z=J(t),\qquad w=J(s)
\]
selected by that arc, and on its logarithmic lift. More explicitly, continue the zero germ along any path of that component avoiding poles, root branch points and coordinate zeros. Deleting these finitely many points preserves connectedness. Every radial approach to a point at infinity on this component can consequently be reached with some logarithmic determinations, fixed along the approach. For Neumann the continued equation on a curve parametrized by \(\tau\) is
\[
 (z'\partial_z-w'\partial_w)U=0.
\]
Indeed a physical tangent in these coordinates is \((z',w')\), and multiplying its real-plane vector by the quarter-turn gives \((iz',-iw')\). The formula in lift coordinates is \(t'U_t-s'U_s=0\). No differentiation of a rival's unknown scattering solution inside its wall is needed.

Write \(d_\pm=d_x\pm i d_y\), so \(d_+d_-=1\), and put
\[
 g=(d_-z+d_+w)/2,\qquad j=(d_-z-d_+w)/2 .
\]
The incident field is \(e^{ikg}\) up to a fixed nonzero translation phase. Its Neumann differential in the above formula is \(ikj'e^{ikg}\). The meromorphic transverse coordinate \(j\) is nonconstant on any nonline curve.

**What worked.** Complexifying the full elliptic-coordinate series permits passing to infinity through any point of the selected algebraic component. A genuinely nonphysical logarithmic branch may be reached, which is accounted for below.

**Where it stops.** Connectivity of the algebraic cover matters. Simply taking outer roots in both variables without checking the selected component would incorrectly exclude the true ellipse itself.

## 2. Estimates at a pole on the selected component

For large \(|t|,|s|\), hence both inverse roots outer, use the actual outgoing layer representation of \(W\) on a fixed real circle surrounding the ellipse. It involves \(H_0^{(1)}(k\rho_y)\) and its source normal derivative against smooth densities on that circle, where
\[
 \rho_y=\sqrt{(z-z_y)(w-w_y)},\qquad z_y=y_1+iy_2,\quad w_y=y_1-iy_2.
\]
Initially it agrees on real exterior points, and then holomorphically when both variables are large. This last continuation is justified on the logarithmic cover of the product of the two exterior coordinate annuli. Choose the logarithms of each source difference as that of the corresponding large variable plus the convergent \(\log(1-z_y/z)\) or \(\log(1-w_y/w)\). Starting on the physical branch and winding either variable adds a fixed Hankel monodromy term proportional to \(J_0\), and may reverse the sign of the square root. Each fixed winding still gives a fixed linear combination of the two Hankel branches based at positive argument. Derivatives obey the same bounds. Along a radial Puiseux parameter approach the arguments of \(t,s\) have bounded continuous lifts, so no unbounded orders of monodromy occur. [Hankel continuation](https://dlmf.nist.gov/10.11) and [large-argument expansions, also for derivatives](https://dlmf.nist.gov/10.17)

**One coordinate at infinity.** If \(t\to\infty\) while \(s\) stays near any fixed nonzero finite \(s_*\), then locally
\[
 |W|+|W_t|+|W_s|\le C e^{C\sqrt{|t|}}
\]
on fixed logarithmic determinations along a ray. To prove this, fix large exterior \(t_0,s_0\). At \(s=s_0\) the circle layer gives \(W(t,s_0)=O(e^{C\sqrt{|t|}})\) along paths in bounded angular sectors leading to the target large \(t\); the distances have magnitude comparable to \(\sqrt{|t|}\). On any fixed compact path from \(s_0\) to a neighborhood of \(s_*\) in \(\mathbb C^*\), \(W(t_0,s)\) is bounded by the holomorphic continuation of experiment 1. The double-integral equation for \(W\) obtained by integrating its displayed PDE from the two initial lines has \(n\)-th iterated integral bounded by \((k^2L_t L_s/4)^n/(n!)^2\) times the sup norm of the initial terms. Here \(L_t=\int |J'(t)dt|=O(|t|)\) and \(L_s=O(1)\) on those two paths. The factorial-square sum is at most \(e^{k\sqrt{L_tL_s}}\), by comparison to the exponential series. Initial logarithmic choices are matched by finite windings of the paths. Cauchy bounds on fixed small complex neighborhoods give the derivatives stated. In this case \(g\) has a pole of the same order as \(t\), with nonzero leading coefficient, while \(j'\) has a pole. Along a ray with \(-\Im g\ge c|t|\), the incident wave contradicts Dirichlet vanishing; its normal differential similarly dominates the scattered differential, as \(t',s'\) have at most polynomial growth in the inverse local parameter. Interchanging \(t,s\) yields the same conclusion. This also applies when \(J(s_*)\) is itself a focus.

**Both coordinates at outer infinity with unequal pole orders.** If \(z,w\) have different pole orders and both roots are outer, the circle layer and its differentiated kernels grow at most a polynomial times \(e^{C\sqrt{|zw|}}\). Here \(\rho_y/\sqrt{zw}\to1\) uniformly up to the choice of sign, and a fixed finite number of sectors and fixed Hankel monodromies suffice. The incident phase \(g\) is led by whichever of \(z,w\) has the larger pole, as is \(j\). A ray with \(-\Im g\) comparable to that dominating modulus again gives a contradiction for both conditions.

**Both coordinates at outer infinity with equal pole order \(p\).** Choose a local parameter with \(h=\sqrt{zw}=\tau^{-p}\), possible because \(zw\) has pole order \(2p\). On the \(2p\) rays \(\tau=r e^{i\pi m/p}\), \(h\) is real and \(\rho_y=\pm h+O(1)\) uniformly in the source point. Both \(z,w\) are comparable in magnitude to \(|h|\). The layer kernels and source normal derivatives are \(O(|h|^{-1/2})\) there. The sum of \(g\) over these \(2p\) points stays bounded as \(r\downarrow0\): all negative Laurent powers, of order at most \(p\), average to zero. Thus along a subsequence on one ray \(\Im g\) is bounded above. The incident field there has modulus bounded below, contradicting a Dirichlet trace.

For the Neumann differential \(L=z'\partial_z-w'\partial_w\), first suppose \(j\) has a pole of order \(l>0\). Then \(|j'|\asymp|\tau|^{-l-1}\) and
\[
 L\rho_y=\frac{z'(w-w_y)-w'(z-z_y)}{2\rho_y}=O(|j'|).
\]
Indeed \(z'w-w'z=2(gj'-g'j)\), with \(|g|\le C|h|\), \(|g'|\le C|h/\tau|\). The terms involving source coordinates cost \(O(1/|\tau|)\) after dividing by \(\rho_y\). Also \(\partial_{\nu_y}\rho_y=O(1)\), and \(L\partial_{\nu_y}\rho_y=O(|j'|)\) by the same explicit differentiation. Hankel derivatives through second order are \(O(|h|^{-1/2})\), giving \(LW=O(|j'|\,|h|^{-1/2})\). The root-averaging subsequence contradicts \(ikj'e^{ikg}+LW=0\).

Finally, if \(j\) stays bounded and the projective plane curve is smooth at this infinity of the base, then the infinity is transverse to the line at infinity. Indeed the distinct projective lines \(T_0=0\) and \(d_-Z-d_+W=0\) both pass through it in homogeneous coordinates \([Z:W:T_0]\). If the first were tangent to a smooth curve, the second would intersect transversely, and \(j=(d_-Z-d_+W)/(2T_0)\) would have a pole. Thus \(g\) is a simple pole on the base, and \(j=j_0+c g^{-m}+O(g^{-m-1})\) for an integer \(m\ge1,\ c\ne0\). The outer roots are locally unramified at this infinity. Take real \(g\to+\infty\). In these coordinates \(z=d_+(g+j),w=d_-(g-j)\), and uniformly for the compact sources
\[
 \rho_y=\pm g(1+O(g^{-1})),
\]
with the quotient analytic in \(1/g\). Consequently each continued compact-source layer, including its normal differential taken with primes denoting \(d/dg\), has a complete expansion in \(e^{ikg}\) and \(e^{-ikg}\) times half-integer powers of \(1/g\). Indeed all metric factors, \(\rho_y/g\), and \(\exp(\pm ik(\pm\rho_y-g))\) on the corresponding branch have convergent integer-power expansions near \(1/g=0\); the Hankel functions and their derivatives contribute the factor \(g^{-1/2}\) and integer subsequent powers. Compactness makes the finite-order error bounds uniform in the source and permits integration at every order. The incident differential has leading term \(-ikmc\,g^{-m-1}e^{ikg}\), of integer order. Divide by \(e^{ikg}\). At each half-integer order preceding \(m+1\), take positive sequences with \(e^{-2ikg}=+1,-1\); equality forces both coefficients to vanish. At order \(m+1\) the nonzero incident coefficient has no other term to cancel it. This rules out the Neumann arc also at an aligned smooth infinity.

**What worked.** Choosing rays by the exact radial variable \(h\) keeps every compact-source distance a bounded imaginary distance from the real axis. The half-integer power separates even a nearly axial Neumann tangent from the forward or backward traveling wave.

**Where it stops.** These bounds apply directly when both inverse roots are outer, or one is outer and the other finite nonzero. They give no automatic contradiction at a mixed outer/inner infinity.

## 3. Which infinities must a plane curve contain?

In the function field of \(C\) write \(A=z^2-f^2,\ B=w^2-f^2\). The inverse roots adjoin \(\sqrt A,\sqrt B\). If their classes are linearly independent modulo squares, the resulting four-sheeted curve is connected: adjoining \(\sqrt A\) could make \(B\) a square only if \(B\) or \(B/A\) was already a square, by squaring \(u+v\sqrt A\). At poles of both \(z,w\) there is then an accessible pair of outer roots, since each individual root is unramified there. At a pole of only one of the two coordinates, its outer root is accessible regardless of the selected finite root of the other. For an arbitrary irreducible curve one obtains exclusion for both boundary conditions by choosing a pole of the nonconstant \(j\); that point falls in one of the first three estimates of experiment 2, with \(j\) unbounded. This is a sufficient square-class criterion even for singular projective models.

Now assume the complex projective plane curve itself is smooth and has degree \(n\ge3\). Let \(D_\infty\) be its line-at-infinity divisor. A meromorphic square root of \(A\) would have poles bounded by \(D_\infty\) and no affine poles, hence after homogenization would be a section of \(\mathcal O_C(1)\). Every such section is the restriction of a linear homogeneous polynomial. Its affine square would give \(A\) as a genuine square polynomial, because a nonzero polynomial of degree at most two cannot vanish along this irreducible degree-\(n\) curve. The two distinct linear factors of \(A\) make this impossible. The same holds for \(B\). Likewise a square root of \(AB\), if one exists, is the restriction of an affine quadratic \(P(z,w)\) since its poles are bounded by \(2D_\infty\). The two section facts follow from the hypersurface restriction exact sequence and \(H^1(\mathbb P^2,\mathcal O(d))=0\) for every integer \(d\). [Projective-space cohomology, Lemma 30.8.1](https://stacks.math.columbia.edu/tag/01XS)

For \(n\ge5\), \(P^2-AB\) would have degree at most four and would vanish identically as a plane polynomial; this is impossible by the four distinct linear factors. Thus the square classes are independent. It remains to treat degrees 3 and 4 when the classes coincide. On the component selected by the trace write \(P=\sqrt A\sqrt B\), with its sign fixed by that component. The remaining two-sheeted cover is connected, and its deck involution reverses both square roots simultaneously.

* The circular points at infinity are \([0:1:0]\) and \([1:0:0]\) in the chosen coordinates. For a real cubic, the two are conjugate. If one lies on the curve, both do, and their intersections with the infinity line must be transverse by equality of multiplicities and total intersection degree three. At either one, exactly one of \(z,w\) has a pole. The other stays finite. The nontrivial square class of the coordinate having the pole allows its outer root on the selected cover. This was already excluded.
* If a dependent smooth quartic contained a circular point, its homogeneous equation would be proportional to
\[
 P_h^2-(Z^2-f^2T_0^2)(W^2-f^2T_0^2),
\]
where \(P_h\) is the degree-two homogenization of \(P\). This nonzero polynomial of degree four vanishes on the irreducible quartic. At \([0:1:0]\) it forces \(P_h=0\) and has every first derivative zero because \(Z=T_0=0\). Interchanging \(Z,W\) gives the same at the other circular point. This contradicts smoothness.

All remaining points at infinity are noncircular, so \(z,w\) have equal pole orders and their ratio is finite nonzero at each. At each of them \(P/(zw)\) tends to \(+1\) or \(-1\). Some limit must be \(+1\). Otherwise
\[
  P+zw=zw\left[1-\sqrt{1-f^2/z^2}\sqrt{1-f^2/w^2}\right]=O(1)
\]
at every infinity, using the square roots near one inside the bracket. This polynomial restriction then has no poles anywhere on the compact curve, so \(P=-zw+c\) on it for a constant \(c\). Squaring puts \(C\) in the zero set of
\[
  f^2(z^2+w^2)-2czw+c^2-f^4 ,
\]
a nonzero polynomial of degree two, impossible. At a \(+1\) infinity the two reciprocal root pairs on the selected component are outer/outer and inner/inner; the involution guarantees access to the first. Experiment 2 gives the final contradiction for either wall, including a smooth infinity aligned with the Neumann incidence.

**What worked.** Projective smoothness makes the possible square roots low-degree sections on the original plane curve. The remaining cubic and quartic cases force a usable infinity even if the two focal square roots are algebraically dependent.

**Where it stops.** A curve smooth on its real oval can have a singular complex projective closure. Then its normalization can have meromorphic square roots not represented by low-degree plane polynomials, so the degree-only conclusion does not apply. The square-class and individual accessible-infinity tests still apply where their stated hypotheses hold. This does not exclude arbitrary nonalgebraic rivals.
