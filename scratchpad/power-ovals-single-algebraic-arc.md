# A single algebraic arc recovers an entire polynomial power oval

Let \(f(t)=c+a[(b+t)^m-b^m]\) with \(a\ne0,\ b>m,\ m\ge3\), and let the true sound-soft obstacle be \(f(\mathbb D)\). At every frequency and prescribed traveling direction, any real-algebraic boundary arc of any matching bounded \(C^2\) rival with connected exterior lies on the true wall, which then constitutes a whole rival boundary component. A connected rival with one such arc equals the true obstacle. The corresponding degree-two result is proved in [the quadratic-oval arc theorem](quadratic-oval-algebraic-rival-rigidity.md). The [power-cover mark theorem](polynomial-power-ovals.md) already proves uniqueness for rivals all of whose boundary components are semialgebraic. The first-order comparison below also covers one isolated arc amid arbitrary other wall components. Physical similarities let us take \(a=1,c=0\) for the proof, so \(f\) has real coefficients.

## The measured weights are hyperbolic metric factors

In the parameter plane the true inverse disks have radius one and centers \(u_i=-b+b\omega_i\), \(\omega_i^m=1\). Let \(I_i(t)=u_i+1/(\bar t-\bar u_i)\). Write \(g\) for a nonempty reduced word of these inversions, \(p_g=g(\infty)\) for its isolated mark, and \(\lambda_g=\lim_{v\to\infty}|v|\,|g(v)-p_g|\). The circle \(L=\{|t+b|=R\}\), \(R^2=b^2-1\), is orthogonal to each reflecting circle, since \(|u_i+b|^2=1+R^2\). Every \(I_i\) preserves \(L\) and its two sides, and every finite-word mark is strictly outside \(L\). Every infinite-word limit is on \(L\): each nested image disk meets \(L\), and its diameter tends to zero. With \(m\ge3\) these limits form a nonempty perfect Cantor set by the disjoint shrinking word disks and at least two choices for every successive letter.

For \(\rho(t)=|t+b|^2-R^2\) one has exactly

\[
                         \lambda_g=\rho(p_g).
\]

Indeed direct substitution gives \(\rho(I_i t)=\rho(t)/|t-u_i|^2=|D I_i(t)|\rho(t)\), using the Euclidean conformal scale for the anti-holomorphic map. Iterate and let \(t\to\infty\); \(|Dg(t)|\sim\lambda_g/|t|^2\). The \(m\)-th root of the angular maximum of the measured order-\(m\) characteristic trace type in the parameter coordinate is a fixed common multiple of \(\lambda_g\). On every unramified finite local graph \(u=S(t)\) of the pulled-back algebraic zero arc, the all-sheet finite-pair Goursat estimates in the [power-cover theorem](polynomial-power-ovals.md) identify the isolated marks on either side, with covariance

\[
                       \lambda(S(t))=|S'(t)|\lambda(t).
\]

Conjugating the second coordinate merely permutes the primary centers and the orbit. Work above a Cantor limit value away from the finitely many projections of poles and ramification points of the normalized algebraic curve, for both coordinates. Choose a regular graph disk. The real-analytic function

\[
             |S'(t)|^2\rho(t)^2-\rho(S(t))^2
\]

vanishes at all the isolated marks in the disk. It vanishes identically: first restrict to the arc of \(L\), where its zeros include a set of limit points with an accumulation point. Its restriction is identically zero. In real-analytic coordinates using \(\rho\) as normal variable, divide the germ by \(\rho\). The quotient again vanishes at every nearby isolated mark, since they lie strictly off \(L\). Iterating forces every Taylor coefficient transverse to \(L\) to vanish. These divisions can all be carried out in the same local coordinate neighborhood by expanding in the normal variable and dropping the first term; equivalently apply them to the germs along a fixed interval of \(L\).

It follows that \(S\) is Möbius. One elementary verification complexifies the identity in \((t,\bar t)\) and fixes the independent second variable \(v\) generically. This gives

\[
 \frac{S'(t)}
 {[(S(t)+b)(S^\#(v)+b)-R^2]^2}
 =
 \frac{1}{(S^\#)'(v)[(t+b)(v+b)-R^2]^2}.
\]

Integrating the two reciprocal-square linear forms makes \(S\) fractional linear. The irreducible curve is its graph since the defining algebraic equation holds on an open piece. At a physical seed the parameter variables were chosen as conjugates, so the anti-Möbius map \(t\mapsto\overline{S(t)}\) fixes the seed arc pointwise and is reflection in a generalized circle. The power-cover theorem excludes a parameter line (it would give a prohibited physical straight arc) and proves that a finite circle has center \(h=p_g\) and radius squared \(\lambda_g\). Its physical inversion will be written \(J\). In particular \(J\) permutes the set of isolated marks together with infinity, sending \(h\) to infinity and conversely. Other finite marks are permuted by finite-pair covariance.

## Comparing the pole correction on the two curves

Let \(g=I_{i_\ell}\circ\cdots\circ I_{i_1}\) have length \(\ell\), with intermediate words \(g_j=I_{i_j}\circ\cdots\circ I_{i_1}\). The composition \(A=J\circ g\) fixes infinity and has Euclidean scale one, since its scale at infinity is \(\lambda_g/\lambda_g=1\). Thus it is an affine isometry. It preserves the isolated marks and their weights. At every finite mark where the composed map \(g\) is finite, use its identity \(\rho(g(t))=|Dg(t)|\rho(t)\) and then covariance for \(J\). The identity for the composed map extends by continuity even when a partial word in \(g\) passes through infinity. At that possible pole \(g^{-1}(\infty)=p_{g^{-1}}\) the equality also follows: if \(g\) has coefficient of modulus \(\lambda_g\) in its expansion \(p_g+C/t+O(t^{-2})\), then \(g^{-1}\) has coefficient of the same modulus at infinity by the explicit fractional-linear inverse (also for the conjugate case). Thus \(p_{g^{-1}}\) and \(A(p_{g^{-1}})=h\) have equal weights. The unique maximal parameter weights are those of the primary centers. Hence \(A\) permutes the regular \(m\)-gon of centers and has one of the forms

\[
 t\mapsto-b+\omega(t+b),\qquad
 t\mapsto-b+\omega(\bar t+b),\qquad \omega^m=1 .
\]

In particular \(f(A(t))=f(t)\) in the first case, and \(f(A(t))=\overline{f(t)}\) in the second.

Here is a precise choice of a holomorphic parameter for the chain. Write \(s=1/v\) near parameter infinity. When \(\ell\) is even, take the starting physical parameter \(v\); when \(\ell\) is odd take \(\bar v\). Apply the words \(g_j\) to this starting parameter. For each \(j\), use \(f\) of the result if it depends holomorphically on \(v\), and its conjugate otherwise. Denote the resulting holomorphic coordinate by \(Z_j(s)\). Its chirality is the first characteristic in the former case and the second in the latter. The terminal \(Z_\ell\) is in the first characteristic; the starting \(Y(s)=Z_0(s)=f(1/s)\) is in the first characteristic for even \(\ell\) and in the second for odd \(\ell\). For \(j\ge1\) the \(Z_j\) are regular at zero, with \(Z_j'(0)\ne0\) and

\[
                 |Z_j'(0)|=|f'(p_{g_j})|\,\lambda_{g_j}.
\]

Consecutive pairs of opposite chiralities form true zero graphs on suitable reached sheets by circle reflection. The conjectured circle supplies the zero graph \((Z_\ell(s),Y(s))\) in first and second characteristic order: its second coordinate is \( \overline{f(A(v))}\) or \( \overline{f(A(\bar v))}\), both equal to \(f(v)\) with the chosen parity. All comparisons use fixed common opposite anchors. At an isolated parameter mark two determinations of the same scattered trace differ by arbitrarily small order-\(m\) exponential type, exponentially negligible relative to a positively growing atomic factor. At parameter infinity every scattered trace has arbitrarily small type on the scale \(|v|^m\). These are all-sheet conclusions, so the individual graph accesses need not join one another.

Put \(a_d=ik\bar d/2,\ b_d=ikd/2\). Suppose a reached graph has one finite, regular coordinate \(Z(s)\) and remote companion \(Y(s)=f(1/s)\). Let \(A_d,B_d\) be the incident coefficients in its finite and remote coordinate, respectively. On each fixed ray with \(\operatorname{Re}(B_d s^{-m})>c|s|^{-m}\), its finite scattered trace obeys

\[
 F(Z(s))=-e^{A_d Z(s)+B_dY(s)}
             \big(1+(A_d/m) Z'(0)s+O(|s|^2)\big).
\]

For completeness, the weighted end of the characteristic integral has length \(O(|s|^{m+1})\). Its kernel is \((Y-w_0)\mathcal J'((Z(s)-Z(u))(Y-w_0))\), where \(\mathcal J(0)=1,\mathcal J'(0)=a_db_d\). On the growing ray the scattered trace is \(-e^{\Phi}(1+O(|s|))\), \(\Phi=A_d Z+B_dY\). In the integral replacing it by \(-e^{\Phi}\) and \(\mathcal J'\) by its constant term costs \(O(|s|^2 |e^\Phi|)\): on the effective end \(|u|-|s|=|s|^{m+1}v\) the kernel argument is \(O(|s|v)\) against \(e^{-cv+C\sqrt{|s|v}}\). The far tail and subcritical remote histories are exponentially negligible. Integration by parts gives endpoint factor \(a_db_d(Y-w_0) Z'/\Phi'=-A_d Z'(0)s/m+O(s^2)\), since \(Y/Y'=-s/m+O(s^2)\). Its remainder after multiplying by \(Y-w_0\) is \(O(|s|^{m+1}|e^\Phi|)\), using \((Z'/\Phi')'=O(|s|^m)\) and the weighted end length. This yields the displayed expansion. On a nongrowing ray the upper order-\(m\) indicator of the trace is zero by the same Volterra estimate with an arbitrarily small positive exponential weight. These are the general-order versions of the [quadratic endpoint correction](quadratic-oval-algebraic-rival-rigidity.md).

Between two successive finite coordinates the kernels stay bounded, so the trace passes to the opposite chirality with a minus sign and an additive error \(O(|s|^{m+1}|e^\Phi|)\) on a growing ray. This follows by absorbing the bounded-kernel unknown integral in the same weight, then substituting the resulting uniform bound. At leading indicator order the transfer preserves the ray indicator even if zero, by the two symmetric finite-pair estimates.

For odd \(\ell\) the true primary graph at \(Z_1\) and the putative graph at \(Z_\ell\) have the same remote coefficient \(b_d\) and finite coefficient \(a_d\). For even \(\ell\) the former has remote coefficient \(a_d\) and the latter has \(b_d\). If \(a_d\ne b_d\), a ray maximizing the real growth of \(b_d s^{-m}\) has strictly smaller real growth in \(a_d s^{-m}\), because they have the same modulus. The first-variable trace predicted by the candidate would have a strictly larger indicator than the one transported from the true primary. Thus the even case requires \(a_d=b_d\). In every surviving case the graphs have the same remote coefficient \(B_d\) and the same nonzero finite coefficient \(A_d\).

After removing \(e^{B_dY}\), the constant factors in the end expansions may include a sign from intermediate transfers. They must coincide by equality of the two traces on the growing ray. Their linear coefficients divided by that common constant are \((1+1/m)A_d Z_1'(0)\) and \((1+1/m)A_d Z_\ell'(0)\), respectively. Therefore

\[
          |f'(p_{g_\ell})|\lambda_{g_\ell}
               =|f'(p_{g_1})|\lambda_{g_1}.
\]

The right side is the maximal physical weight, attained only at a primary mark by the strict depth inequality in the power-cover theorem. Hence \(\ell=1\). Its circle is one of the actual unit circles.

Its physical image is the whole true oval, disjoint from the entire compact projected exceptional set and from the critical value. At each point where the rival boundary meets that oval the continued true field therefore provides an analytic physical total across the rival wall by a fluid access avoiding the compact totally disconnected projected marks. Local continuation of the coincident arc follows the unique analytic nodal branch with its given tangent, even at a critical zero of a real component of the total: the leading planar harmonic polynomial has simple zero directions. The points of local coincidence are consequently both open and closed in the true oval, so that oval is the entire rival boundary component. Any additional boundary component would have to lie in the true exterior and contain no algebraic arc.
