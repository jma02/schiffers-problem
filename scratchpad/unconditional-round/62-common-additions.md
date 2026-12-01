# What identical small additions can do to the difference of two one-wave patterns

Fix two sound-soft solids \(D,K\) with \(C^2\) walls and connected exteriors, a wavenumber \(k>0\), and the prescribed incident plane from \(d\). Write \(F_i(\omega,s)\) for the far coefficient in the convention \(w_i(r\omega,s)=r^{-p}e^{ikr}(F_i(\omega,s)+O(1/r))\), \(p=(n-1)/2\). Set \(A(\omega,s)=F_D(\omega,s)-F_K(\omega,s)\) and \(R=A(\cdot,d)\). The positions available for the additions can be restricted to the entire exterior of **any** ball enclosing both primaries. Their original geometric disagreement stays fixed.

If \(R\ne0\), the first-order changes in \(R\) produced by adding finitely many of the **same** small sound-soft balls to both configurations are dense, with positive strengths, in the real Hilbert space underlying \(L^2(S^{n-1};\mathbb C)\). In particular a single arbitrarily distant common addition can strictly decrease \(\|R\|_2^2\); other positions strictly increase it. At an exact plane match, the closed cone of changes instead equals the orthogonal complement of the regular incident densities specified below. All statements concern the original plane and all listening directions.

## The linearized additions

The response to one small ball with center \(z\) is a common nonzero dimensional constant, times a positive strength, times
\[
 B_z(\omega)=U_D(z,d)U_D(z,-\omega)-U_K(z,d)U_K(z,-\omega).
\]
For a finite set of distinct fixed centers the first-order contributions add. For example in three dimensions the strength can be taken to be the radius \(a\), with constant \(-1\). To see the normalization, the leading monopole has charge \(-4\pi a\,U_i(z,d)\); the far coefficient of the native point Green function is \(U_i(z,-\omega)/(4\pi)\) by mixed reciprocity.

More generally use the native Green single layer on each small sphere and scale its boundary to the unit sphere. For \(n\ge3\), after factoring out the Laplace scale the self operator tends to the invertible Laplace single layer \(H^{-1/2}\to H^{1/2}\). This follows for the free part from the unit-sphere single layer at frequency \(ka\to0\); the smooth regular part of the native Green kernel contributes \(O(a^{n-2})\) in the scaled operator. The right side tends to the constant \(-U_i(z,d)\). Integration of the limiting density gives that constant times the Newtonian capacity of the unit ball. Off-diagonal blocks between distinct fixed centers are smooth and of lower order. In the plane the constant mode of the scaled logarithmic layer has leading eigenvalue \(|\log a|/(2\pi)\) in total-charge coordinates, and its zero-mean block is invertible. The positive strength is then \(2\pi/|\log a|\). Taking all strengths to be \(t\lambda_j\), \(\lambda_j>0\), gives the claimed finite positive combinations as \(t\downarrow0\). The small-ball limit is taken at fixed locations. [Small-soft-body expansion](https://arxiv.org/abs/1208.6458) · [Mixed reciprocity](https://webdoc.sub.gwdg.de/ebook/e/2000/mathe-goe/habilita.pdf#page=40) · [Planar disk expansion in a native exterior](../passive-small-disks-and-positive-wall-moment-control.md)

## Why all angular directions of change are available

First ignore the common scalar multiplier of \(B_z\). Let \(g\in L^2(S^{n-1})\) satisfy \(\Re\int B_z\bar g\ge0\) at every allowed \(z\), and set
\[
 V_i(z)=\int U_i(z,-\omega)\overline{g(\omega)}\,d\sigma(\omega),
 \qquad C_g(e)=\int A(e,-\omega)\overline{g(\omega)}\,d\sigma(\omega).
\]
The \(V_i\) have the same incident Herglotz wave and their outgoing difference has far field \(C_g\). That incident wave tends to zero uniformly at large distances. Approximate the density in \(L^1\) by smooth functions, use stationary phase for the latter, and bound the remaining integral by the \(L^1\) error. Thus \(V_i(re)=o(1)\) uniformly. Expanding \(U_D V_D-U_K V_K\), its real part times \(r^p\) is
\[
       \Re\{e^{ikr(1+d\cdot e)}C_g(e)\}+o(1).
\]
For every \(e\ne-d\) the phase runs through the whole unit circle. Nonnegativity forces \(C_g(e)=0\), also at \(-d\) by continuity. Rellich gives \(V_D=V_K=:V\) in the unbounded joint exterior. There our inequality reduces exactly to \(\Re(WV)\ge0\), where \(W=U_D(\cdot,d)-U_K(\cdot,d)\) is outgoing with far field \(R\). Reciprocity gives one additional identity,
\[
        0=C_g(-d)=\int R(\omega)\overline{g(\omega)}\,d\sigma(\omega).
\]

Suppose \(R\ne0\). For a nonnegative smooth angular test \(\psi\), expand \(\int\psi(e)\,r^{2p}\Re[W(re)V(re)]\,d\sigma(e)\). On any sequence with \(e^{2ikr}\to\eta\) the limit is
\[
 \int\psi(e)\Re\{R(e)[c_{\rm in}\overline{g(e)}+\eta b(e)]\}\,d\sigma(e),
 \qquad |\eta|=1,
\]
where \(c_{\rm in}=(2\pi/k)^p e^{i\pi p/2}\) and \(b\in L^2\) is the **full outgoing coefficient** of \(V\), including the outgoing part of its incident Herglotz field. This is a weak angular limit. For the incident term integrate first in \(e\), against the smooth amplitude \(\psi(e)r^pe^{-ikr}W(re)\), which equals \(\psi R+O(r^{-1})\) with any fixed number of angular derivatives. The two stationary points of the phase \(-\omega\cdot e\) give the stated incoming coefficient and the antipodally evaluated outgoing one. The remainder after scaling is \(o(1)\) uniformly in \(\omega\) by rotation and the derivative bounds. Integration against \(g\in L^1\) is therefore legitimate. The scattered part of \(V\) has an ordinary uniform outgoing expansion.

The limit is nonnegative for every such test and every \(\eta\). Using a countable dense set of \(\eta\)'s gives almost everywhere
\[
       \Re(c_{\rm in}R\bar g)\ \ge\ |R b|.
\]
The left side has zero integral by reciprocity. The real analytic \(R\) is nonzero almost everywhere, hence \(b=0\) almost everywhere. Conservation of flux for the lossless obstacle gives \(\|b\|_2=|c_{\rm in}|\|g\|_2\). This identity follows first for smooth incident densities by integrating the current over large spheres, then for \(L^2\) by continuity of the scattering operator. Consequently \(g=0\). Real Hilbert-space separation proves density of the positive cone; multiplying it by the physical nonzero constant preserves density.

If \(R=0\), the two original total fields agree in the common exterior. Every \(g\) with \(C_g=0\) therefore annihilates every \(B_z\) there, and the first oscillation argument proves the converse for every supporting functional. In this case the closed physical cone is the complex subspace \(\{g:C_g=0\}^\perp\). Reflection and conjugation identify its orthogonal complement with the regular returning inputs of the pair. For distinct primaries that dimension is finite by restriction to a discrepancy chamber. An isolated matching plane can have no regular returning inputs, so density can occur even at an exact match. [Returning inputs and chamber dimension](22-relative-angular-cost.md)

## A common change that improves every nonzero discrepancy in a finite list

For one unequal pair use \(g=R\) above, without imposing a sign. Then \(C_R(-d)=\|R\|_2^2>0\). At a direction \(e\ne-d\) sufficiently near \(-d\), the sign of the first variation of \(\|R\|_2^2\) can be chosen by taking \(r\) on successive phases of \(e^{ikr(1+d\cdot e)}\). The dimensional small-ball constant is the same for all pairs. Given a finite list, choose \(e\) close enough for every nonzero discrepancy, then choose the same phase and an arbitrarily large \(r\). A sufficiently small ball at \(re\) strictly decreases **all** those pairwise squared distances. The opposite phase strictly increases them. For an exactly matching pair, the far field of its first variation, divided by its known scalar and multiplied by \(r^pe^{-ikr(1+d\cdot e)}\), instead tends to \(A(\cdot,-e)\), uniformly in the receiver. A direction avoiding the finitely many agreeing incidences for each such distinct pair therefore separates all its zero distances when the small ball is added. This last comparison uses a modified experiment.

In three dimensions the normalization makes the upstream sensitivity particularly simple. With the ball centered at \(-rd\), let \(E(a)=\|F_{D\cup B_a}-F_{K\cup B_a}\|_2^2\) at that center. For every pair with \(E(0)>0\),
\[
                         \lim_{r\to\infty} r\,E'(0+)/E(0)=-2 .
\]
For \(k=1\) and concentric primary spheres of radii \(0.7,1.3\), this ratio was \(-1.96934\) at \(r=60\) and \(-1.99495\) at \(r=500\). At \(r=500\) a direct two-sphere solve with added radius \(0.001\) gave \(-1.99496\) for the corresponding difference quotient. The independent boundary and truncation checks are in the [reproducible calculation](62-sphere-check.py).

## Moving a fixed common obstacle

The corresponding large-distance calculation also works at **fixed size**. Let \(Q\) be any fixed nonempty smooth sound-soft obstacle in its own coordinates, and translate it by \(re\). Use \(R_r\) for the column difference after the identical addition to both solids. Uniformly in observation direction,
\[
\begin{split}
R_r(\omega)=R(\omega)
 &+r^{-p}e^{ikr(1+d\cdot e)}F_Q(-e,d)A(\omega,-e)\\
 &+r^{-p}e^{ikr(1-\omega\cdot e)}F_Q(\omega,e)R(e)
 +O(r^{-p-\min(1,p)}).
\end{split}
\]
To verify the formula, surround each fixed component group by a fixed free sphere in its local coordinates. The outgoing solution map from incident data near the group to its outgoing Cauchy traces on that sphere is bounded. The transfer from one sphere's outgoing field to incident data near the other has norm \(O(r^{-p})\) by the Green representation and its differentiated far expansion. The coupled equations for the two incident fields therefore have a convergent reflection series for large \(r\); terms involving at least two transfers cost \(O(r^{-2p})\). In the first transfer from \(Q\) to the primary, the translated incident plane contributes \(e^{ikr d\cdot e}\), the propagation contributes \(r^{-p}e^{ikr}F_Q(-e,d)\), and the incoming direction at the primary is \(-e\). In the reverse transfer the primary contributes \(r^{-p}e^{ikr}F_i(e,d)\), illuminating \(Q\) from \(e\). Translation of its outgoing pattern back to laboratory coordinates supplies \(e^{-ikr\omega\cdot e}\). Bounded local spatial derivatives of the transfer errors are \(O(r^{-p-1})\), again by the same expansion. The direct scattering of \(Q\) cancels upon subtraction.

For \(R\ne0\) and \(e=-d\) this proves, for any fixed size and shape of \(Q\),
\[
 \frac{\|R_r\|_2^2}{\|R\|_2^2}
       =1+2r^{-p}\Re F_Q(d,d)+o(r^{-p}).
\]
The other interference integral oscillates in \(\omega\) and tends to zero. This fractional change depends only on \(Q\). Near the upstream direction, adjusting the range phase again gives a strict decrease or increase for an entire finite list, now for the **same fixed obstacle** \(Q\). Indeed \(F_Q(d,d)\ne0\) by the optical theorem, and \(\int A(\omega,-e)\bar R(\omega)\,d\sigma\) tends to the positive squared norm as \(e\to-d\). At a bare plane match the leading residual instead has norm \(r^{-p}|F_Q(-e,d)|\,\|A(\cdot,-e)\|_2\), nonzero for generic \(e\) when the primaries are distinct. The scattered field of \(Q\) supplies the second incidence direction in this computation.

## Distance to the prescribed-plane result

The cone is dense in angular \(L^2\); pointwise forward evaluation is not continuous in that norm. The result permits first-order corrections at any prescribed relative precision, with center choices and strengths dependent on that precision. It gives no uniform bound on the cost of a correction. Indeed the uniform far expansions of both reciprocal plane totals give \(\sup_{|z|\ge L}\|B_z\|_2=O(L^{-p})\); a fixed nonzero linearized correction from beyond \(L\) requires total strength at least of order \(L^p\). Consequently the downhill directions do not construct an exact second obstacle by iteration. A nonzero exact match between distinct primaries (meaning a common physical pattern with \(R=0\)) remains possible on these tests. An earlier finite-dimensional chamber argument actually excludes exact repair by shared material lying entirely beyond a pair-dependent radius. [Exact remote exclusion](45-disjoint-sources.md)
