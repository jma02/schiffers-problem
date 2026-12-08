# A weighted native-disk trace test at one incident frequency

Eleven measured complex Fourier coefficients exclude each of the three [third-order flat-contact columns](323-native-barrier.md) and a neighborhood of each column from the data of every sound-soft native fitting the disk of radius $2.31$ at unit frequency. In the normalization below, an ordinary Euclidean radius of $1/114688$ on orders $-5,\ldots,5$ suffices. Every higher coefficient is unrestricted. The same radius works at each column's original reporting radius. At each center an exactly optical outgoing completion matching orders $-4,\ldots,4$ passes the corresponding tilted-work test. The final two sections give the bounds and the sharpness constructions. [Exact finite-data check](326-optical-cylinder.py)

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

## A high-order bound for optimizing over unknown outgoing columns

For the real affine tilt there is a direct bound on the infinite quadratic tail. Use the two real clock components of the complex total trace. On each order let $K$ be the same positive-definite real $2\times2$ clock matrix, set $d=\sqrt{\operatorname{cond}(K)}$, and write $\|v\|_K^2=v^*Kv$. Equip the real sine/cosine coefficients with Parseval weights, or use the unitary Fourier coefficients of both clock components. The homogeneous exterior conormal acts by the real matrix $\Gamma_n$ of complex multiplication by $k(H^{(1)}_n)'(ka)/H^{(1)}_n(ka)$ on each real angular harmonic. The prescribed incident plane contributes a separate linear forcing.

Suppose $V$ has only Fourier orders $|n|\geq M$, where $M\geq3$. A single sufficient Hankel seed and an arithmetic condition are

\[
 ka\,|H^{(1)}_{M-1}(ka)/H^{(1)}_M(ka)|\leq1,\qquad 2M-1\geq(ka)^2 .
\]

The three-term recurrence propagates the first bound to all higher orders. The derivative recurrence then gives $\|a\Gamma_n+|n|I\|_K\leq d$. For $h=1+t\cdot x$, put $b=a|t|$, $p=2b+b^2$, and

\[
 c=1-d/M-p(1+d/M)\sqrt{1+2/M}.
\]

If $c>0$ and the empty normal eigenvalues at $\kappa$ are nonnegative from order $M-1$ onward, then the homogeneous high-order part of minus the weighted work is at least

\[
 \langle hV,\Lambda_{B,\kappa}hV\rangle_K
       -\Re\langle h^2V,\Gamma V\rangle_K
 \ \geq\ \frac{c}{a}\sum_{|n|\geq M}|n|\,\|V_n\|_K^2.                 \tag{4}
\]

Use normalized arclength in these pairings. The first term is nonnegative by the single-order bandwidth of $h$. For the unweighted second term the derivative estimate gives the lower factor $1-d/M$. The sum of the absolute Fourier coefficients of $h^2-1$ is at most $p$. Each shift is at most two orders. On the tail, its pairing with $\Gamma V$ costs at most $(1+d/M)\sqrt{1+2/M}$ times the weighted squared norm divided by $a$: apply Cauchy–Schwarz after scaling coefficient $n$ by $\sqrt{|n|}$, using $|m|/|n|\leq1+2/M$ for paired nonzero orders. This proves (4).

The mixed quadratic entries connecting the retained and omitted modes occur only within two orders of the cutoff, so they can be computed from the exact band matrices. More explicitly, if the remaining real linear functional of each omitted coefficient is $\Re(L_n^*V_n)$, completing squares in (4) subtracts at most $a\sum_{|n|\geq M}\|L_n\|_{K^{-1}}^2/(4c|n|)$. This includes the mixed quadratic entries when the retained coefficients are held fixed. A nonnegative optical multiplier adds a positive semidefinite homogeneous quadratic tail. The incident forcing and the additional contact readings enter the remaining linear-tail sum. A uniform wall certificate still requires verified values of that sum, the finite completed form and its lower bound over position and curvature.

At $ka=296/125$, $k=1$, take $M=17$, $\operatorname{cond}(K)\leq4$ and $|t|\leq1/20$. The verifier checks the squared Hankel seed is below $1/30$ and the coefficient $c$ in (4) exceeds $7/12$, using $\sqrt{1+2/17}<18/17$. The empty normal eigenvalues are positive in these orders for $\kappa a<2.40$ by the alternating-series argument above.

## Thirteen measured coefficients suffice at the original radii

Let $a$ be one of the three tabulated native radii, let $b_n^*$ be its corresponding flat-contact column, and normalize outgoing coefficients by $\sum_{n\in\mathbb Z} b_n H^{(1)}_{|n|}(r)e^{in\theta}$. Retain $h=1+(2/25)x_1$ and $\kappa=628/625$. Every outgoing completion satisfying

\[
  \sum_{|n|\leq6}(1+|n|)\,|H^{(1)}_{|n|}(a)(b_n-b_n^*)|^2
            \leq (1/1024)^2                                       \tag{5}
\]

and having an $H^{1/2}$ rim trace gives **full-complex tilted work less than $-7/100$ per unit circumference**. Thus no sound-soft native obstacle fitting the closed disk gives far-field coefficients in (5). There are thirteen complex readings and no condition on the remaining measured coefficients. If only orders $|n|\leq5$ are fixed, there is at each radius a finite outgoing completion with work greater than one. The cutoff in (5) is sharp for this single scalar inequality at these three centers. [Complete verifier](326-contact-cylinder.py)

Let $D=\Lambda_{B,\kappa}$, $\Gamma_n=(H^{(1)}_{|n|})'(a)/H^{(1)}_{|n|}(a)$ and $H$ denote multiplication by $h$. Define the opposite of the normalized full-complex work by $E(F,G)=\langle HF,DHF\rangle-\Re\langle H^2 F,G\rangle$. Outgoing differences satisfy $\Delta G=\Gamma\Delta F$. For any reference $(F_c,G_c)$ set

\[
 \ell=2HDH F_c-H^2G_c-\Gamma^* H^2F_c,\qquad
 A(X,Y)=\langle HX,DHY\rangle-\langle H^2X,\Gamma Y\rangle .
\]

If $F=F_c+W$, then $E(F,G)=E(F_c,G_c)+\Re\langle W,\ell\rangle+\Re A(W,W)$. To choose a useful reference, the verifier adds a symmetric dyadic trace correction to orders $7,\ldots,18$ of the original column and adds its exact outgoing conormal. An approximate stationary-point solve selects these dyadic numbers. All bounds below are subsequently checked by outward interval arithmetic over the original optical-root interval. This correction preserves (5).

Set $M=7$ and $\|W\|_*^2=\sum(1+|n|)|W_n|^2$. Split $W=L+V$ into orders $|n|<M$ and $|n|\geq M$, and put $v^2=\sum_{|n|\geq M}|n||V_n|^2$. The verifier obtains

\[
 E(F_c,G_c)>13/100,\quad
 \sum_{|n|<M}\frac{|\ell_n|^2}{1+|n|}<20^2,\quad
 \sum_{|n|\geq M}\frac{|\ell_n|^2}{|n|}<10^{-6},\quad c>1/3.
\]

Here $c$ is the coefficient from (4) with $K=I$. For every order, $|D_n|,|\Gamma_n|\leq16(1+|n|)$. Low orders are directly enclosed, and the two recurrences used in (4) give these bounds above the cutoff. Multiplying by $h$ has $\|\cdot\|_*$ operator norm at most $1+\sqrt2(2a/25)$ by the two Fourier shifts, whose norms are at most $\sqrt2$. Its square is below two. Therefore $|A(X,Y)|\leq64\|X\|_*\|Y\|_*$. Since $\|V\|_*\leq\sqrt{8/7}\,v$, the mixed terms cost at most $140\|L\|_*v$. With $\delta=1/1024$, (4) and completion of one square now give

\[
 E(F,G)\geq \frac{13}{100}-20\delta-64\delta^2
          -\frac{a}{4c}\left(\frac1{1000}+140\delta\right)^2
       >\frac7{100}.
\]

The infinite reference tails in these scalar bounds are explicit. For $n\geq25$ every term in $\ell_n$ uses only the incident plane, and the conormal estimates above give

\[
 |\ell_n|\leq(1+2a/25)^2\!\left[L_{n-3}+
                      3(n+1)L_{n-2}/a\right] <6L_{n-3}.
\]

Both signs of the single-order energy have absolute value at most $3L_{n-3}^2$ per signed index by $|D_n|\leq n/a$ and the pressure and conormal tail bounds. Thus $72L_{22}^2/(1-(a/46)^2)<10^{-28}$ bounds the discarded squared dual norm and the absolute discarded work separately. For the sharpness check one allows a dyadic trace correction already from order six through order eighteen. It preserves the eleven readings $|n|\leq5$, and direct interval evaluation gives $E<-1$. This completion tests the scalar work condition alone.

If the obstacle touches its reporting circle, apply the exclusion on a radius decreasing to $a$ from above. All interval inequalities establishing the positive $7/100$ margin have strict slack and depend continuously on the reporting radius near $a$. This includes the finite Bessel values, the tail bounds, and the low-coefficient norm for any fixed column. The same dyadic reference corrections in trace coordinates work throughout a sufficiently small interval. Even at the closed boundary of (5) one can increase $\delta$ slightly in the last square-completion estimate. A slightly larger free rim therefore gives the same contradiction without taking a trace on the obstacle contact set.

### Fifteen coefficients at a common reporting radius of 2.31

At $b=231/100$ use the same three outgoing columns as separate centers. Set $h=1+(2/25)x_1$, $\kappa=201/200$, and

\[
 T(x+iy)=\tfrac18\big[(3x+5y)+\tfrac i2(-5x+3y)\big].
\]

For each center the tilted work of $TU$, divided by circumference, is less than $-1/100$ whenever

\[
 \sum_{|n|\leq7}(1+|n|)|H^{(1)}_{|n|}(b)(b_n-b_n^*)|^2
                         \leq (1/4096)^2.                           \tag{6}
\]

This excludes all natives in the closed disk of radius $2.31$. The fifteen readings leave every higher coefficient free. At each center a finite outgoing completion preserving just $|n|\leq6$ gives the same work greater than $1/100$. [Original- and common-rim interval checks](326-contact-cylinder.py)

In the unweighted Euclidean norm on the measured outgoing coefficients, a radius of $1/59392$ is sufficient in (5), and $1/1216512$ is sufficient in (6). The verifier bounds $\max_{|n|<M}\sqrt{1+|n|}\,|H_{|n|}^{(1)}|$ by $58$ and $297$, respectively.

To reproduce the proof use real sine and cosine angular harmonics; each coefficient is a two-vector of physical clock components. In the transformed coordinates the homogeneous conormal acts by

\[
  T\Gamma_n T^{-1}
    =\begin{pmatrix}\Re\Gamma_n&-2\Im\Gamma_n\\
             (\Im\Gamma_n)/2&\Re\Gamma_n\end{pmatrix}.
\]

Apply the preceding proof to these transformed traces, using the transpose in the gradient, $M=8$ and $d=2$ in (4). Parseval gives $\|TL\|_*\leq(\sqrt{34}/8)\|L\|_*\leq\|L\|_*$, so (6) controls the transformed low norm even for nonsymmetric competitors. The reference is even. Its sine gradient vanishes, and the high-order bound covers both sine and cosine perturbations. The new verified constants are

\[
 E(F_c,G_c)>21/1000,\qquad c>1/6,\qquad
 \|\ell_{\rm low}\|_{*'}<20,\qquad
 \left(\sum_{|n|\geq8}|\ell_n|^2/|n|\right)^{1/2}<1/1000 .
\]

Here $\|\cdot\|_{*'}$ is the dual of $\|\cdot\|_*$. The reference-tail calculation uses $|T\Gamma_nT^{-1}|\leq2(n+1)/b$ on high indices. The gradient bound there becomes $(1+2b/25)^2[L_{n-3}+4(n+1)L_{n-2}/b]<6L_{n-3}$, with $L_n=(b/2)^n/n!$. Substituting $\delta=1/4096$ in the same completed square yields $E>1/100$. Interval evaluation of an independent correction starting at order seven gives the sharpness example. Every conormal in the construction is calculated from the original complex outgoing wave.

### Eleven coefficients with exact optical flux

At each of the three original radii every optically normalized outgoing completion satisfying

\[
 \sum_{|n|\leq5}(1+|n|)|H^{(1)}_{|n|}(a)(b_n-b_n^*)|^2
                          \leq (1/8192)^2                           \tag{7}
\]

has full-complex tilted work less than $-1/40$. At each center there is an optically normalized completion fixing $|n|\leq4$ exactly with work greater than one. Thus eleven readings suffice for the original tilt and the optical identity together, and the next smaller symmetric angular band does not suffice for those two tests. At the common radius $2.31$, the sharpness completions fixing $|n|\leq6$ can likewise be made exactly optical, with transformed work greater than $1/200$. The fifteen-mode conclusion (6) holds with the optical identity included. [Optical multiplier and exact-completion verifier](326-optical-cylinder.py)

Write $p_n=i^{|n|}$ for the plane's regular angular coefficients and

\[
 O(b)=\sum_{n\in\mathbb Z}\big(|b_n|^2+\Re(\overline{p_n}b_n)\big).
\]

Physical sound-soft scattering satisfies $O(b)=0$. Use $E+87O$, with $E$ the negative of the tilted work. For a correction $v_n$ to the rim trace the change in the outgoing coefficient is $v_n/H^{(1)}_{|n|}(a)$. Thus the optical term adds a positive semidefinite homogeneous quadratic form; it can be dropped when bounding the final unknown perturbation. At the corrected reference $b^c$, the gradient to add to $\ell_n$ is $87(2b_n^c+p_n)/\overline{H^{(1)}_{|n|}(a)}$. Its constant is computed by differencing the optical polynomial between $b^c$ and the exact original root $b^*$, for which $O=0$.

Select symmetric dyadic reference corrections on orders 6 through 18 using the same stationary-point solve with the new multiplier. With $M=6$ the verified values for $E+87O$, the two dual gradient norms, and the coercivity coefficient are respectively greater than $13/200$, less than $310$, less than $1/1000$, and greater than $1/4$. The bound $64$ for the work's homogeneous bilinear form is unchanged. The additional optical quadratic term is nonnegative on the entire difference, so it incurs no low/high cross penalty. The factor $140$ still covers $128\sqrt{7/6}$. At $\delta=1/8192$ the completed square therefore gives

\[
 E+87O \geq 13/200-310\delta-64\delta^2
              -\frac{a}{4c}(1/1000+140\delta)^2>1/40 .
\]

For the additional gradient tail, the artificial reference has $b_n^c=0$ for $|n|>18$. Starting at $n_0=25$, the seed and recurrence give $|H_{n+1}^{(1)}|/|H_n^{(1)}|>20$. Hence both signs of the squared tail cost at most $2\cdot87^2/(25|H_{25}^{(1)}(a)|^2(1-1/400))<10^{-28}$. The finite-direction and persistence arguments used for (5) apply to (7).

For sharpness at the original radius, start the dyadic correction at order $m=5$ and then vary both outgoing coefficients $b_{\pm m}$ by $t p_m$. Let $b^c$ denote this dyadically selected trace reference before the last adjustment. The optical polynomial becomes

\[
 O(b^c)+2t\{1+2\Re(\overline{b^c_m}p_m)\}+2t^2 .
\]

Its signs at $t=\pm1/32$ are opposite. Interval bounds on the tilted work throughout that interval give $E<-1$. Namely, if $Y=H^{(1)}_m(a)p_m$, the linear term in $E$ is $2t\Re(\overline Y\ell_m)$ and the quadratic coefficient is

\[
 2\left[\Big(D_m+\frac{b_h^2}{4}(D_{m-1}+D_{m+1})\Big)|Y|^2
 -(1+b_h^2/2)\Re(\overline Y\Gamma_mY)\right],\qquad b_h=2a/25.
\]

This follows by directly multiplying the two isolated modes by $1+b_h\cos\theta$. For the independent common-rim check start instead at $m=7$, use $Y=T(H_m^{(1)}p_m)$ and the transformed conormal, and vary $|t|\leq1/16384$. The same sign check and quadratic evaluation give $E<-1/200$. The intermediate value theorem selects an exactly optical parameter in each case; the perturbed columns preserve all lower angular readings exactly.

### Eleven coefficients on the common rim

At $b=2.31$, $\kappa=1.005$, replace the two clock weights by

\[
 T_1(x+iy)=\tfrac19\big[(8x+y)+i(-x+8y)/32\big].
\]

For all three reference columns, every exactly optical completion within the weighted radius $1/8192$ on $|n|\leq5$ has tilted work of $T_1U$ strictly below $-1/50$. The weights are $(1+|n|)|H_{|n|}^{(1)}(b)|^2$ as in (7). At the three original radii and this common rim the exact checks give

\[
 \max_{|n|\leq5}\sqrt{1+|n|}\,|H^{(1)}_{|n|}|<14.
\]

Thus the unweighted Euclidean radius $1/(14\cdot8192)=1/114688$ on the eleven measured outgoing coefficients suffices in all four reporting disks. The norm of $T_1$ is $\sqrt{65}/9<1$. An exactly optical completion fixing $|n|\leq4$ has transformed work greater than $1/200$ at each center, so order five is sharp for this particular transformed-work and optical pair. [Unified interval checker](326-optical-cylinder.py)

Use $E+\tfrac1{16}O$ with $E$ defined for $T_1U$. For each real angular harmonic the homogeneous conormal in the two transformed coordinates is a real matrix with diagonals $\Re\Gamma_n$ and off-diagonals $-32\Im\Gamma_n$, $(\Im\Gamma_n)/32$. The Wronskian gives $a\Im\Gamma_n=2/(\pi|H_n^{(1)}(a)|^2)$, writing $a=b$ here. For all $n\geq6$ the Hankel seed and recurrence from (4) bound $|a\Re\Gamma_n+n|\leq1$ and $|H_n^{(1)}|\geq|H_6^{(1)}|$. The checker verifies $1+64/(3|H_6^{(1)}|^2)<9/8$. Thus the transformed conormal differs from $-(n/a)I$ in Euclidean operator norm by at most $9/(8a)$. In (4) one can use $9/8$ in place of $d$ in the formula for $c$; indeed that proof only uses the bound on the transformed conormal error. The result has $c>1/4$ even with the strongly unequal clock weights.

Use transformed trace coordinates to select dyadic corrections on orders 6 through 18. The physical outgoing change from a transformed trace step $v_n$ is $T_1^{-1}v_n/H_n^{(1)}$. The optical gradient consequently contributes $(T_1^{-1})^*((2b_n^c+p_n)/\overline{H_n^{(1)}})/16$. The verifier uses $\|T_1^{-1}\|<36$ for its remote tail and $\|T_1\Gamma_nT_1^{-1}\|\leq(n+9/8)/a$ for the work tail. It obtains the lower bound $53/1000$ at the corrected reference and upper dual gradient norms $200$ and $1/1000$. For low orders the empty conormal is bounded by $16(1+n)$ and the transformed exterior conormal by $48(1+n)$; the seed extends these bounds to high orders. This gives $128$ and $280$ for the absolute homogeneous bilinear and mixed bounds used above. The completed lower bound at $\delta=1/8192$ is therefore

\[
 \frac{53}{1000}-200\delta-128\delta^2
     -\frac{a}{4c}(1/1000+280\delta)^2>\frac1{50}.
\]

For the sharpness completion the initial dyadic correction starts at order $m=5$. The optical polynomial again changes both physical coefficients $b_{\pm5}$ by $t p_5$. It has opposite signs at $t=\pm1/54$. With $Y=T_1(H_5^{(1)}p_5)$ the same one-mode quadratic evaluation gives $E<-1/200$ throughout that interval.
