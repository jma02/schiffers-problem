# A weighted native-disk trace test at one incident frequency

Let $B=B_a(0)$, let $k^2<\lambda_1(B)$, and let a sound-soft obstacle lie strictly inside $B$. Write $u$ for any real quadrature of the physical total field at wavenumber $k$, extended by zero across the obstacle. Its Cauchy traces on the rim are $f=u$ and $g=\partial_n u$, with the outward normal of the disk. The proof requires only the variational sound-soft condition and a free collar of the rim. For a closed bounding disk one can work on slightly larger disks and take limits whenever the indicated limiting traces exist.

For every real vector $t$ with $k^2+|t|^2<\lambda_1(B)$, put $h(x)=\exp(t\cdot x)$ and $\kappa=\sqrt{k^2+|t|^2}$. Then

\[
 \mathcal D_t(f,g)=\int_{\partial B}h^2fg
       -\langle hf,\Lambda_{B,\kappa}(hf)\rangle\ \geq\ 0.                 \tag{1}
\]

Here $\Lambda_{B,\kappa}$ is the empty disk's real Dirichlet-to-Neumann map at the indicated auxiliary frequency. Both $f$ and $g$ come from the single measured frequency $k$. The calculation at $t=0$ is the [ordinary native-clock inequality](180-quadrature-budget.md).

Indeed, the variational equation tested with $h^2u$, including its outer boundary term, gives

\[
 Q_\kappa(hu)=\int_{\partial B} h^2fg+
        \int_B (|\nabla h|^2-(\kappa^2-k^2)h^2)u^2,
 \qquad Q_\kappa(v)=\int_B(|\nabla v|^2-\kappa^2v^2).
\]

The bulk term vanishes for the exponential. Minimizing $Q_\kappa$ at trace $hf$ proves (1). Taking all clocks gives a positive semidefinite $2\times2$ matrix by polarization. The same test follows for any positive Lipschitz $h$ with $|\nabla h|\leq\sqrt{\kappa^2-k^2}\,h$, because then the displayed bulk term is nonpositive.

## A finite-band choice

For $h(x)=1+t\cdot x$ take $a|t|<1$ and $\kappa^2=k^2+|t|^2/(1-a|t|)^2<\lambda_1(B)$. On the rim, $h$ has Fourier orders zero and one. In the complex Fourier basis, let $H$ denote multiplication by $h$, let $F,G$ be the two trace coefficient columns, and take the empty-rim matrix $D_{nn}=\kappa J_{|n|}'(\kappa a)/J_{|n|}(\kappa a)$. Dividing (1) by the circumference gives

\[
        \Re (HF)^*(HG)-(HF)^*D(HF)\geq0.
\]

With coefficients normalized by $1/(2\pi)$, this formula is exact for every real native clock. Only terms with angular orders at distance at most two couple. For $a=296/125$, $k=1$, even $|t|=1/10$ is permitted: $a\kappa<2.40<j_{0,1}$, by squaring the rational expression and using the disk ground-root bound. The same Fourier expression with smooth exponential multiplication gives the sharper version (1).

For $h_\epsilon=1+\epsilon e\cdot x$, differentiating the finite-band expression at zero gives

\[
 \partial_\epsilon\mathcal D_0
      = 2\int_{\partial B} (e\cdot x) f(g-\Lambda_{B,k}f).
\]

The auxiliary squared frequency changes by $O(\epsilon^2)$. An explicit outgoing column at the original plane incidence proves that these moments strengthen the joint unweighted-clock and optical constraints. Write $J=J_0(ka)$ and $H=H^{(1)}_0(ka)$. Give the outgoing field the single coefficient $b_0=-J/H$ and take all higher coefficients zero, so that the exterior total is

\[
 U(x)=e^{ikx_1}+b_0 H^{(1)}_0(k|x|).
\]

The optical identity holds since $|b_0|^2+\Re b_0=0$. The constant Fourier mode of $U$ vanishes at the rim, and all positive-order modes are regular. Thus every real clock has zero unweighted work. For $u=\Im U$ the trace and its constant residual are

\[
 f=\sin(ka\cos\theta),\qquad
 g-\Lambda_{B,k}f
 =\Im\!\left(\frac{-2i}{\pi a H}\right)
 =-\frac{2J}{\pi a|H|^2}.
\]

Here the Bessel Wronskian gives the conormal. Integrating $x_1f$ uses the first plane-wave Fourier coefficient and yields $2\pi a^2 J_1(ka)$. Hence the derivative for $e=(1,0)$ is $-8aJ_0(ka)J_1(ka)/|H|^2<0$ throughout $0<ka<j_{0,1}$. Every sufficiently small positive tilt therefore excludes this radiating, optically normalized column. This partial-wave construction illustrates the algebraic relaxation and makes no assertion that the column has a supporting wall contact.

## Three certified third-order wall-contact columns

The three [forward flat-contact columns](323-native-barrier.md) satisfy the optical identity, all unweighted clock budgets and the third tangential reading. One real tilt excludes all three. Set $k=1$, $h=1+(2/25)x_1$, $\kappa=628/625$ and $u=3\Re U+5\Im U$. For each native radius in the table, $\kappa a<2.40<j_{0,1}$ and $(2/25)^2\leq(\kappa^2-1)(1-2a/25)^2$. The right side minus the left side of the weighted minimization inequality, divided by the rim circumference, has the following strict upper bounds. [Interval verifier](326-contact-moment.py)

| Native radius | Upper bound on weighted work per unit circumference |
| --- | ---: |
| $921/400=2.3025$ | $-20.4515$ |
| $2303/1000=2.303$ | $-20.4079$ |
| $461/200=2.305$ | $-20.2476$ |

The verifier first replays the original contact and optical-root checks. It encloses the two contact-determined scattered modes over the full optical-root interval and evaluates the new weighted Fourier sum through order $M=20$. The columns are even. In their complex exponential Fourier normalization $f_{-n}=f_n$, multiplication by $h$ sends $f_n$ to $f_n+(a/25)(f_{|n-1|}+f_{n+1})$ for $n\geq0$. Conormals obey the same rule.

For $n>M$ the shifted pressure and conormal use only incident coefficients: the outgoing column ends at order 16. Put $L_n=(a/2)^n/n!$. The alternating Bessel series and $J'_n=(J_{n-1}-J_{n+1})/2$ give $|f_n|\leq5L_n$ and $|g_n|\leq5L_{n-1}$ in this range and its neighboring orders. In particular $|(hf)_n|\leq5(1+2a/25)L_{n-1}$ and $|(hg)_n|\leq5(1+2a/25)L_{n-2}$. For $x=\kappa a$ the same series gives

\[
 0<\frac{xJ_{n+1}(x)}{J_n(x)}
 \leq\frac{x^2}{2(n+1)(1-x^2/(4(n+1)))}<1.
\]

Hence the omitted empty normal eigenvalues $(n-xJ_{n+1}/J_n)/a$ are positive. Dropping their subtracted contribution costs nothing in an upper bound. The remaining work tail, with cosine weights two, is bounded above by

\[
 \frac{50(1+2a/25)^2 L_{M-1}^2}{1-(a/(2M))^2}<10^{-25}.
\]

These strict bounds resolve the three individual columns. A full flat-support exclusion must also rule out the other outgoing columns satisfying the contact equations.

## A signed current moment from the same illumination

Let $Z$ be a complex linear combination of the two real quadratures of $U$. Write $F,G$ for its rim traces and $J_Z=\Im(\overline Z\nabla Z)$. For a real vector $t$ put $s=t\cdot x$, $h=1+is$ and $\kappa^2=k^2+|t|^2<\lambda_1(B)$. Then

\[
  \langle hF,\Lambda_{B,\kappa}(hF)\rangle
  \leq\int_{\partial B}\big[(1+s^2)\Re(\overline F G)
                      +2s\Im(\overline F G)\big]\,dS.             \tag{2}
\]

Use the complex Hermitian energy. Expanding $\nabla(hZ)$ and testing the equation for $Z$ with $|h|^2Z$ accounts for the real part of the cross term. The imaginary part contributes $2\int_B\Im(\bar h\nabla h)\cdot J_Z=2\int_B t\cdot J_Z$. The current identity $\int_B t\cdot J_Z=\int_{\partial B}s\Im(\overline F G)$ follows by taking the imaginary part of the weak equation with test $sZ$, which is admissible at the obstacle. The remaining volume term in $Q_\kappa(hZ)$ is $-|t|^2\int_Bs^2|Z|^2\leq0$. Empty-disk minimization proves (2). Taking the two independent complex coefficients of $Z$ gives a Hermitian $2\times2$ constraint. As above, products involve at most two angular neighbors. This signed measurement uses the native current through the same fixed rim.

One can also take $h=e^{is}$. In that case the bulk remainder vanishes and the first rim weight on the right is exactly one. Its Fourier multiplier has infinite bandwidth.

The two finite-band tests can be combined. For a unit vector $e$, $s=e\cdot x$ and $h=1+(\alpha+i\beta)s$, let $m=\min_{-a\leq s\leq a}|1+(\alpha+i\beta)s|>0$. Choose $\kappa^2=k^2+(\alpha^2+\beta^2)/m^2<\lambda_1(B)$. Since $\Im(\bar h\nabla h)=\beta e$, (2) holds with first weight $|h|^2$ and second weight $2\beta s$. The minimum is an elementary convex quadratic minimization on $[-a,a]$. Both off-center moments then enter one quadratic form with the same two-order Fourier bandwidth.

The derivative tests admit arbitrary smooth angular probes. Extend a real smooth rim function $\phi$ to a real smooth function on $\overline B$. For $h=1+i\epsilon\phi$, take $\kappa^2=k^2+\epsilon^2\|\nabla\phi\|_\infty^2$. The current cross term integrates to $2\epsilon\int_{\partial B}\phi\Im(\overline F G)$ by the weak equation. The bulk remainder is nonpositive. For $h=1+\epsilon\phi$ take $\kappa^2=k^2+\epsilon^2\|\nabla\phi\|_\infty^2/(1-|\epsilon|\|\phi\|_\infty)^2$, with $|\epsilon|\|\phi\|_\infty<1$. Both auxiliary frequencies are subcritical for sufficiently small $|\epsilon|$. The two derivatives of the respective right sides minus the empty-rim work are

\[
 2\int_{\partial B}\phi\,\Im\big[\overline F(G-\Lambda_{B,k}F)\big],
 \qquad
 2\int_{\partial B}\phi\,\Re\big[\overline F(G-\Lambda_{B,k}F)\big].
\]

The derivative of the frequency itself is zero. Consequently, if the unweighted complex work vanishes, the full family forces $\overline F(G-\Lambda_{B,k}F)=0$ on the rim. This conclusion holds for formal smooth Cauchy data passing the family, so it can be applied before a sound-soft realization has been found.

## An explicit first-moment bound at positive work

Return to a real clock $(f,g)$, write $Hf$ for its empty-disk Helmholtz lift at the original frequency, and abbreviate $\Lambda=\Lambda_{B,k}$. Write $D=\int_{\partial B}f(g-\Lambda f)$, and set $\delta=\lambda_1(B)-k^2>0$. For each real smooth $\phi$ on the closed disk,

\[
 \left|\int_{\partial B}\phi f(g-\Lambda f)\right|^2
 \leq D\left[
 \int_{\partial B}\phi^2 f g-\langle\phi f,\Lambda(\phi f)\rangle
 +\|\nabla\phi\|_\infty^2
 \big(\|Hf\|_{L^2(B)}+\sqrt{D/\delta}\big)^2\right].            \tag{3}
\]

For the proof take the two zero-rim vectors $u-Hf$ and $\phi u-H(\phi f)$. Their Gram matrix in the positive Dirichlet form $Q_k$ has diagonal entries $D$ and $\int_{\partial B}\phi^2fg-\langle\phi f,\Lambda(\phi f)\rangle+\int_B|\nabla\phi|^2u^2$. Their mixed entry is $\int_{\partial B}\phi f(g-\Lambda f)$ by the weak equation and orthogonality to empty lifts. The spectral gap bounds $\|u-Hf\|_{L^2(B)}\leq\sqrt{D/\delta}$. Substituting the resulting mass bound in the Gram determinant proves (3). With $\phi=x_j$ the measured part of (3) again uses Fourier orders separated by at most two.

Either test can be added as a quadratic multiplier at a proposed support point together with the three contact rows and the optical identity. Concluding a uniform contact exclusion requires a verified positive lower bound for the completed quadratic form on the whole position and curvature panel, including angular tails. Off-diagonal couplings in the finite-band choices must be included in that lower bound.
