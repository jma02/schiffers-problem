# Exact characteristic order and an exclusion for nonalgebraic rival ends

For a planar sound-soft host with regular univalent exterior chart
\[
 f(w)=a w+b_0+\sum_{\ell=1}^p b_\ell w^{-\ell},
 \qquad a b_p\ne0,\qquad p\ge2 ,
\]
fix any positive frequency and one traveling plane. Set \(X=f(w),\,Y=f^\#(v)\) as independent characteristic coordinates, with \(f^\#\) denoting coefficient conjugation. Write \(U(w,v)\) for the native total on the logarithmic cover. For **every fixed nonzero ordinary** \(w=w_0\) the order of \(U(w_0,v)\) at \(v=0\) is precisely
\[
 \tau=\frac{p+1}{2}.
\]
Here ordinary means \(f'(w_0)\ne0\), and order refers to growth \(\exp(C |v|^{-\tau})\) on one full turn of bounded log arguments. The upper estimate holds, and no smaller positive exponent works. The interchanged assertion holds as well. The proof actually rules out order strictly below \(\tau\) on a compact open sector of \(w\) uniformly over a full small \(v\)-annulus.

The upper estimate follows from the triangular characteristic proof in [the entire-equation note](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/entire-equation-for-rival-walls.md), in its section on all inverse branches. The lower estimate below uses the measured logarithmic jump and the zero identity on the **original** circle. It does not require that any second circle exist.

## 1. Reducing a hypothetical lower exponent to a Fourier expansion

Suppose instead that on a fixed \(w\) edge the growth is bounded by
\(\exp(C |v|^{-p\sigma})\) with
\[
          \tfrac12\le \sigma < (p+1)/(2p).
\]
This hypothesis propagates to arbitrary compact \(w\)-sets and any bounded ranges of lifted arguments. Indeed changing a log sheet adds a multiple of the regular compact-source Bessel layer, of growth \(\exp(C|v|^{-p/2})\) for bounded \(X\). Moving the fixed edge in \(w\) along compact paths costs the same additional exponential factor by the integrated characteristic equation \(4 U_{wv}=-k^2 f'(w)(f^\#)'(v)U\). A Goursat rectangle with path variations \(D_1,D_2\) in \(X,Y\) costs at most \(\sum_{j\ge0}(k^2D_1D_2/4)^j/(j!)^2\le e^{k\sqrt{D_1D_2}}\) times the suprema of its two incoming edges, up to a constant. Here \(D_1=O(1),D_2=O(|v|^{-p})\). On the other edge, \(v\) fixed and \(w\to\infty\), the total has growth at most \(\exp(C|X|)\) by the [outer-characteristic bound](../scratchpad/annular-double.md).

Work where \(|X|,|Y|\) are both sufficiently large, on the outer inverse at \(w=\infty\) and the inner inverse at \(v=0\). Take independent logarithms, and put
\[
 R=k\sqrt{XY},\qquad \xi=\sqrt{Y/X},\qquad
 \Psi_\nu=\xi^\nu J_\nu(R)
   =(kY/2)^\nu\sum_{l\ge0}\frac{(-k^2XY/4)^l}{l!\Gamma(l+\nu+1)} .
\]
In particular the sign convention for \(\xi\) here interchanges the coordinates of [the two-lift argument](two-lift-compatibility.md). The scattered physical outgoing compact-source layer, continued on these large physical coordinates from the outer-outer chart, is called \(S\). Its jump under a single positive turn of either \(X\) or \(Y\) is the same regular Bessel potential \(P\ne0\). In this note \(P\) includes its jump normalization. Its nonvanishing follows from the nonzero measured far field. The true \(U\), on the present outer-inner chart, has jump \(P\) under one positive turn of \(X\), and jump **\(-P\)** under **\(p\)** positive turns of \(Y\). Indeed these correspond respectively to one positive \(w\)-turn and one negative \(v\)-turn. The logarithmic jumps in \(w,v\) agree with the measured jumps by holomorphic continuation from the outer-outer region. [Period calculation](schwarz-period-exclusion.md)

By the ordinary Bessel addition formula,
\[
 P=\sum_{n\in\mathbb Z} b_n\Psi_n,\qquad
 |b_n|\le C B^{|n|}/|n|!.
\]
For negative integer \(n\) we use \(J_{-j}=(-1)^j J_j\) in the coefficient convention. Define
\[
 T=\sum_{n\in\mathbb Z} b_n\,\left.\partial_\nu\Psi_\nu\right|_{\nu=n},
 \qquad \gamma=-\frac{p+1}{2\pi i p}.
\]
The jump of \(T\) in \(X\) is zero and its jump under one positive \(Y\)-turn is \(2\pi i P\). The field \(D=U-S-\gamma T\) therefore solves the homogeneous characteristic equation and is single valued in \(X\) and \(Y^{1/p}\) in the product of large annuli.

Here are convergence details. On each bounded range of lifted arguments, \(T\) converges locally normally for large \(|X|,|Y|\) and has growth at most \(\exp(C\sqrt{|Y|})\) for bounded \(X\) in this product, and \(\exp(C\sqrt{|X|})\) with \(Y\) fixed in it. For \(n\ge0\) use \((l+n)!\ge l! n!\) in the displayed series for \(\Psi_\nu\); differentiating inserts at most logarithms of \(Y\) and \(2+l+n\). For \(n=-j<0\) and \(l\ge j\), set \(h=l-j\). The bound reduces to the series in \(h,j\) with terms \((C |XY|)^h(C|X|)^j/[(h!)^2(j!)^2]\) times those logarithmic losses. For \(l<j\), the reciprocal gamma factor has derivative of modulus \((j-l-1)!\). Using \((j-l-1)!/j!\le1/l!\) bounds these terms by \((C|X|)^l/(l!)^2\) times \((C/|Y|)^{j-l}\). These estimates prove the assertions. The layer \(S\) has the same one-sided growth bounds by its compact support and the order-zero Hankel series.

Expand \(D\) in its convergent double Laurent series in \(X,Y^{1/p}\). Denote a coefficient at \(X^m Y^d\) by \(a_{m,d}\), \(m\in\mathbb Z,\ d\in p^{-1}\mathbb Z\). The recurrence
\[
 (m+1)(d+1)a_{m+1,d+1}=-(k^2/4)a_{m,d}
\]
kills every term with \(m<0\) or \(d\) a strictly negative integer. The other diagonals are determined by \(a_{0,d}\) or \(a_{m,0}\). Thus
\[
 D=\sum_{\nu\in p^{-1}\mathbb Z} c_\nu\Psi_\nu ,
 \quad
 \begin{cases}
 |c_\nu|\le C B^\nu/\Gamma(1+\nu)^\delta,&\nu\ge0,\\
 |c_\nu|\le C B^{|\nu|}/\Gamma(1+|\nu|),&\nu<0,\ \nu\notin\mathbb Z,\\
 |c_\nu|\le C B^{|\nu|},&\nu<0,\ \nu\in\mathbb Z ,
 \end{cases}
 \qquad \delta=\sigma^{-1}-1.
 \tag{1}
\]
For \(\nu\ge0\), Cauchy extraction on a fixed large \(X\)-circle and \(|Y|^\sigma\asymp 1+\nu\) bounds \(a_{0,\nu}\) by \(C B^\nu/\Gamma(1+\nu)^{1/\sigma}\). Multiply by \((2/k)^\nu\Gamma(1+\nu)\). For negative nonintegral \(\nu\), take both radii fixed and use the gamma reflection identity on this discrete lattice. For \(\nu=-j\) a negative integer use \(a_{j,0}\), the \(X\) growth bound \(\exp(C|X|)\) and the factor \(j!\). The sums group absolutely convergent Laurent series on compact subproducts.

## 2. A single growing sector on the native wall

The true zero identity continues to all \(w\ne0,\ v=1/w\) on opposite log lifts. As \(w\to\infty\), \(X\sim a w,\ Y\sim\bar b_p w^p\). In the local parameter \(w^{-1/2}\) the functions \(\xi,R\) have poles of orders \(a_1=p-1,\ b_1=p+1\). Reparametrize near zero by \(t\) so that \(\xi=t^{-a_1}\) exactly. Put \(q=\log\xi\), \(t=e^{-q/a_1}\), so
\[
 R(q)=C_*e^{\beta q}(1+o(1)),\qquad
 \beta=(p+1)/(p-1)>1/\delta,
 \qquad R(q+2\pi i a_1)=R(q).
\]
All inverse and logarithm choices here come from one determination of \(\log X,\log Y\) on a simply connected sector. The choices permit \(q\) to vary over any fixed imaginary interval by continuing them; on the true wall the lifted \(v\) is exactly \(1/w\). Changing the additive constants of logarithms to match the chosen sector can be done at the outset, using the inverse roots and the actual value of \(U\) there.

Write \(s\to+\infty,\ r=e^s,\ N=\lceil A r^{1/\delta}\rceil\), where \(A\) is a large fixed constant. Use a fixed box \(|\Re q-s|\le2,\ |\Im q|\le T_0\), with \(T_0\) large enough to include two full periods of length \(2\pi a_1 p\) and a fixed open disk where the chosen determination of \(R\) has argument between \(-\pi/3\) and \(-\pi/6\). By a shift in the imaginary interval this is always possible. We only require a smaller box for the periods. Throughout the box \(M=\min |R|\asymp r^\beta\), so \(N/M\to0\).

Use the analytic approximations \(E_\nu(R)\) of the normalized outgoing Hankel multipliers from [§3 of the two-lift argument](two-lift-compatibility.md), with \(|\nu|\le N\). The same construction works for real orders and a bounded complex neighborhood. The Riccati coefficients depend polynomially on \(\nu^2\), with the same majorants. For the recurrence proof the starting orders lie in the fixed compact set within distance one of \([0,2]\). Their fixed-order asymptotic and its derivative hold uniformly there, or follow from the same terminal Volterra equation. The recurrence and residual bounds are unchanged. For negative orders use \(H_{-\nu}^{(1)}=e^{i\pi\nu}H_\nu^{(1)}\), so the normalized multiplier is even in \(\nu\). Cauchy's estimate in \(\nu\) gives the same exponential accuracy, with one derivative, on reducing the neighborhood. The corresponding incoming bounds follow by conjugation. On the full box \(E_\nu,1/E_\nu,\partial_\nu E_\nu\) are bounded by \(\exp(o(N))\) uniformly and consecutive integer ratios are \(1+o(1)\).

On the chosen open disk divide the zero identity \(S+\gamma T+D=0\) by the growing factor \((2/(\pi R))^{1/2}e^{i(R-\pi/4)}\). The outgoing layer \(S\) has a Graf expansion \(\sum_{n\in\mathbb Z} s_n \xi^n H_n^{(1)}(R)\), with factorially decaying coefficients. We choose its determination on this disk with no added \(J_0\) periods; changing \(S\) by an entire multiple of \(P\) simply adjusts \(D\). The regular Bessel function is half the sum of the two Hankel functions. Only the outgoing half contributes to the following analytic approximation, with error \(O(e^{-cN})\):
\[
 \begin{split}
 \mathcal A(q)={}&
 \sum_{|n|\le N}s_n e^{n(q-i\pi/2)}E_n(R(q))
 +\tfrac12\sum_{\substack{|\nu|\le N\\p\nu\in\mathbb Z}}
     c_\nu e^{\nu(q-i\pi/2)} E_\nu(R(q))\\
 &+\tfrac{\gamma}{2}\sum_{|n|\le N} b_n e^{n(q-i\pi/2)}
       \left[(q-i\pi/2)E_n(R(q))+
                 \left.\partial_\nu E_\nu(R(q))\right|_{\nu=n}\right].
 \end{split} \tag{2}
\]
The logarithms in \(\Psi_\nu\) are chosen so that \(\log R\) on the selected disk uses this near-positive argument. Terms proportional to an extra constant multiple of \(P\) would only alter the periodic coefficients in (2).

For detail on the errors, the recurrence bound on Hankel multipliers through all nonnegative real orders \(j\), and on a complex neighborhood with its first derivative, is \(C(1+C(1+j)/|R|)^{j+1}\), by the fixed compact starting interval and recurrence. In the compact-order expansion up to \(N\) the exponentially decaying half has the extra factor \(e^{-c' M}\). The absolute coefficient sum including the angular factors is \(\le\exp(C r^{1/\delta}+o(N))\) by (1) and Stirling, with \(C\) independent of \(A\). Hence the \(O(e^{-2N})\) approximation errors and the incoming half are negligible for large \(A\). Tails of the factorially decaying coefficients of \(S,T\) and the negative nonintegral orders are exponentially small by the same recurrence bound, since \(r/M\to0\) and \(N\ge A r\). For the derivative terms in \(T\), the explicit logarithm costs only \(O(1+s)\). For the positive regular orders \(N<\nu\le |R|\), (1) and the recurrence give a sum dominated by terms \((C r/\nu^\delta)^\nu\). For \(\nu>|R|\), use the [Poisson integral for \(J_\nu\)](https://dlmf.nist.gov/10.9.E4), which gives
\[
 |J_\nu(R)|\le e^{|\Im R|}(|R|/2)^\nu/\Gamma(1+\nu).
\]
The normalized terms then cost at most a constant times \(\sqrt{|R|}(C r |R|/\nu^{1+\delta})^\nu\), and \(r/|R|^\delta\to0\). Finally the negative integral tail uses \(|J_{-j}(R)|\le e^{|\Im R|}\) from the integer integral formula, leaving \(C\sqrt{|R|}(C/r)^j\). Thus \(c>0\) in the error on the disk may be fixed independently of all sufficiently large \(A\).

## 3. The extra logarithm cannot disappear

The **analytic approximation** \(\mathcal A\), unlike the asymptotic equality with the true field, is holomorphic on the full box and bounded there by \(\exp(C_1 r^{1/\delta}+o(N))\), where \(C_1\) is independent of \(A\). On the chosen fixed disk its modulus is at most \(O(e^{-cN})\). On any fixed compact subbox the two-constants theorem, or a finite chain of overlapping three-circle inequalities after translating by \(-s\), gives the bound
\[
 \log |\mathcal A|\le -\theta cN+(1-\theta)C_1 r^{1/\delta}+o(N)
\]
for some \(\theta>0\) depending on the boxes and disk only. Choose the subbox to include the two full periods on \(\Re q=s\). Choosing \(A\) sufficiently large makes this at most \(-c_2 N\) for some \(c_2>0\). This step does not apply a Hankel asymptotic across a Stokes line.

Set \(T_1=2\pi a_1p\). Subtract (2) at \(q\) from (2) at \(q+iT_1\). Every factor is periodic in this shift except the explicit \(q\) in the last sum. Since \(\gamma\ne0\), the result is
\[
 \sup_{\Re q=s}\left|
   \sum_{|n|\le N} b_n e^{n(q-i\pi/2)}E_n(R(q))
 \right|=O(e^{-c_2N}).
\]
The supremum refers to the periodic approximating sum. Return to \(t=e^{-q/a_1}\). The [constant-coefficient extraction in §4](two-lift-compatibility.md) applies without change. Indeed divide by the term \(e^{m(q-i\pi/2)}E_m\) where \(|b_m|r^m\) is maximal. For each off-diagonal constant coefficient move the circle \(|t|=r^{-1/a_1}\) inward or outward by the factor \(e^{1/a_1}\) giving a weight \(e^{-|n-m|}\). The ratio \(E_n/E_m\) can be replaced by \(E_n/E_m-1\) at this off-diagonal coefficient. Its bound \(e^{\epsilon_s|n-m|}-1,\ \epsilon_s\to0\), follows from the uniform ratio estimates throughout the box. Summing costs only \(o(1)\) of the diagonal maximum. Thus \(\max_{|m|\le N}|b_m|r^m\le e^{-c_2 N+o(N)}\), contradicting any fixed nonzero measured coefficient.

This proves the claimed exact growth order. In fact the proof rules out even **minimal type** at that order, i.e. a bound \(\exp(o(|v|^{-\tau}))\) on the full fixed edge. To make the estimates explicit, at \(\sigma=(p+1)/(2p)\) assume minimal type. The coefficient \(B^\nu\) for positive orders in (1) can then be taken with any \(B>0\), at the cost of a fixed prefactor \(C_B\), by optimizing Cauchy's bound with an arbitrarily small growth constant. Use \(N=\lceil\epsilon r^\beta\rceil\) with \(\epsilon>0\) fixed and small. In the multiplier proof \(D_{\rm maj}=C_0(N+8N+1)\) is \(O(\epsilon M)\). The log bound is \(O(\epsilon N)\) and its derivative \(O(\epsilon^2)\); the initial factorial residual, Cauchy tail and recurrence errors still give \(O(e^{-2N})\) for sufficiently small \(\epsilon\). The ratio errors are \(O(\epsilon)\). In (2) the positive-order coefficient sum has log bound \(O((B r)^\beta)+o(N)\). The positive tail is bounded as before by choosing \(B\) small compared with \(\epsilon^{1/\beta}\). All other coefficient costs are \(o(N)\). First choose \(\epsilon\) small compared with the fixed interpolation weight \(\theta\) and the box constants, then \(B\) sufficiently small. The propagated exponential bound, division by \(E_m\) and the geometric off-diagonal sum still give the same contradiction. In this refinement the off-diagonal fraction need only be less than \(1/2\).

## 4. A forbidden family of complex zero graphs

Here is a direct consequence for **unrestricted rival walls**, conditional on a property of their complex continuation. Suppose for every sufficiently small \(\rho\) there is a zero graph of the native total of the form
\[
        (w,v)=(g_\rho(v),v),\qquad
           \rho/2\le |v|\le 2\rho
\]
on each of finitely many overlapping angular sectors covering the annulus. It suffices that there be a uniformly bounded number of sectors of uniformly bounded angle in a full log turn, and graphs defined on neighborhoods of those closed sectors. They need not agree between sectors or scales. Assume their \(w\)-values lie in a fixed compact annulus in \(\mathbb C^*\), with lifted arguments bounded by a fixed constant, and with the indicated lifted \(v\) arguments. Assume also that **the total variations of the chosen log lifts \(\log g_\rho\) along every radial segment used below are uniformly bounded**. This follows by Cauchy's estimate when those lifts are bounded on sectors with fixed extra margins in \(\log v\). Then **no such family exists**. A logarithmic sheet adjustment by an integer of at most polynomial size in \(1/\rho\) is allowed separately on each sector.

To see this, take the supremum of \(U\) over a fixed closed disk of log \(w\)-coordinates large enough to contain all chosen lifts and a fixed ordinary point, with \(|v|=2\rho\) and a full turn. Let this bound be \(B(2\rho)\), increased to at least one. In a fixed sector choose a radial segment \(v(t)\) from \(2\rho e^{i\theta}\) to \(\rho e^{i\theta}\), and use \(A=\log w\) in the disk. For a zero on the chosen lift, integrate the characteristic equation between \(A_g(t)=\log g_\rho(v(t))\) and \(A\) at the final \(t\), starting at \(v(0)\). This gives
\[
 \begin{split}
 U(A,t)={}&U(A,0)-U(A_g(t),0)\\
 &-\frac{k^2}{4}\int_{A_g(t)}^{A}
       \frac{d}{da}f(e^a)
       \int_0^t\frac{d}{ds}f^\#(v(s))\,U(a,s)\,ds\,da .
 \end{split}
\]
The two \(A\)-integral endpoints here move with \(t\); a direct iteration would give just one factorial. To retain the second factorial, first use the graph path itself in the \(A\)-coordinate. Use the graph to recover \(U(A_g(s),t)\) from \(U(A_g(s),0)\) and the zero diagonal \(U(A_g(t),t)=0\). On \(s\ge t\) the formula integrates the first variable from \(t\) to \(s\), the second from 0 to \(t\), always in this triangle. Both decrease on iteration. On \(s<t\) move the already bounded part of the integral into the forcing. On the remaining triangle the first variable increases and the second decreases. Both triangle estimates therefore cost at most a polynomial in \(\rho^{-p}\) times \(\exp(C\rho^{-p/2})\), by the two factorials in the ordered integrals. This includes the trace at the fixed graph starting point \(A_g(0)\) throughout the radial segment. An ordinary rectangle from that fixed point to any other \(A\) in the disk has the same estimate. Self-intersections or stationary points of the graph path do not affect the integral formula.

The increase in the bound from replacing the initial or final lift by one of polynomial winding is additive and bounded by \(\exp(C\rho^{-p/2})\), by the measured Bessel jumps. Thus with modified constants
\[
 B(\rho)\le B(2\rho)\exp(C\rho^{-p/2}).
\]
Dyadic iteration implies the forbidden fixed-edge order \(p/2\). This proves the exclusion.

**Scope.** A local real zero arc is not by itself a family of graphs reaching these annuli. Existence of that complex continuation would have to be proved for the class being tested.

## 5. Every isolated nonmeromorphic end of finite exponential order forces a level

Let \(w(z),v(z)\) be a nonconstant lifted continuation of a matching wall arc, holomorphic without zeros on a whole punctured neighborhood \(|z|>R_0\). The lifted total and its conjugate vanish on the corresponding log branches. Suppose both functions have finite exponential order there, for example \(|w|+|v|\le C\exp(C|z|^N)\) for some finite \(N\). If **either function has an essential singularity at infinity**, then \(wv\) is constant. In particular the original real wall arc is a circle level of \(f\). No algebraicity of this continuation, injectivity on the end, bound on the individual winding numbers, or prior equality of the two pole orders is assumed.

Write
\[
 w=z^a\exp(G(z)+A(1/z)),\qquad
 v=z^b\exp(H(z)+B(1/z)),
 \tag{3}
\]
where \(a,b\) are integers, \(A,B\) are holomorphic near zero and \(G,H\) are polynomials without constant terms. Indeed removing the winding from each function gives a holomorphic logarithm. In its Laurent series the part with negative powers is bounded near infinity, so the entire part has real part bounded above by a polynomial in \(|z|\). Borel–Carathéodory and Cauchy's inequalities make it a polynomial. Put \(n=\max(\deg G,\deg H)\ge1\). In each fixed sector the two log lifts have size \(O(|z|^n+\log|z|)\) on a fixed determination, and the same is true for their sheet indices relative to bounded arguments.

### 5.1. A dominant exterior coordinate cannot occur

Put \(D_w=1+|w|+|w|^{-p}\), \(D_v=1+|v|+|v|^{-p}\). There cannot be disks around arbitrarily large \(z\) on which \(w\) grows at least as a positive power of \(|z|\), \(D_v=o(|w|)\) uniformly, and the values of \(w\) cover all arguments. The symmetric obstruction holds with \(v\) dominant. To see this, write the native solution and its conjugate as their opposite incident planes and two corrections. For large exterior \(w\), the corrections on bounded log arguments obey
\[
 \log^+|\text{correction}|
       \le C(1+\sqrt{|w|}+D_v+\sqrt{|w|D_v}).
\]
Use the outer-characteristic bound for the scattered term on a fixed opposite edge, the finite exponential type bound for a fixed \(w\) on the other edge, and the Goursat rectangle with physical variations \(O(|w|)\) and \(O(D_v)\). The same estimate holds for the incoming correction. Passing to the actual log sheets adds at most \(O(1+\log |z|)\) on this logarithmic scale, since the additive jumps are the compact-source regular layers with bounds \(C\exp(C\sqrt{|w|D_v})\). At an argument where the plane's \(X\)-phase has maximal imaginary part in modulus, one incident modulus is \(\exp(c|w|+o(|w|))\), impossible for joint zeros. The dominance argument uses the actual slope \(a_{\rm lead}\ne0\) of \(f\) at infinity.

Whenever \(\deg G=n\), a disk of radius \(K|z|^{1-n}\) about a large \(z\), for a sufficiently large fixed \(K\), supplies all arguments of \(w\) while changing the two log moduli by bounded amounts. This follows from the linear term of \(G\) on the rescaled disk, with nonzero limiting derivative modulus and quadratic remainder \(O(|z|^{-n})\), and the lower-degree terms. The corresponding observation holds for \(H\).

### 5.2. Polynomial alignment

If only one polynomial has degree \(n\), a ray of positive leading real part for that polynomial gives the forbidden dominance. If both have degree \(n\) but their leading coefficients are not real multiples, take a ray where the leading real part of \(H\) vanishes and that of \(G\) is positive. This again gives dominance. If the leading multiple is positive, it must be one, by comparing on any open sector with both leading real parts positive. In that sector \(G-H\) must be constant as well: any nonconstant difference has a nonzero leading real part on some ray in that sector, giving an unbounded log-modulus gap. The same argument forces \(a=b\) if \(G=H\).

This last, comparable exterior case is impossible. In such a positive sector the angular variable \(\sqrt{Y/X}\) has modulus bounded above and away from zero. Choose points tending to infinity with \(k^2XY\) positive real by varying within the small disks just described. The derivative of the logarithm of \(XY\) has leading term \(2G'\), so such points exist by the same phase variation. At them the two physical outgoing and incoming corrections on the outer-outer chart are \(O(|XY|^{-1/4})\) on fixed determinations, since each source phase differs by \(O(1)\) from a real argument. The jumps have the same bound. Even the polynomial number of sheet terms tends to zero since \(|XY|\) grows exponentially in \(|z|^n\). But the product of the two opposite incident waves is one.

It remains that \(H=-\alpha G+J\), with \(\alpha>0\) and \(\deg J<n\). We claim \(J=0\). Otherwise put \(m=\deg J\ge1\). Among the \(2n\) rays of vanishing leading real part of \(G\), one has strictly positive leading real part of \(J\). Indeed the \(2n\) leading real parts of \(J\) sum to zero and cannot all vanish for \(1\le m<n\). At each large radius choose a nearby angle at which \(\Re(H(z)+b\log z)=0\), possible by the nonzero angular derivative of order \(|z|^n\) for the leading harmonic. There \(\Re G\) is positive of order \(|z|^m\), again forbidden by §5.1. Hence
\[
                    H=-\alpha G .
\]
Let \(d=b+\alpha a\). Choosing the same angles of bounded \(v\) when \(d>0\) gives \(|w|\asymp |z|^{d/\alpha}\) and contradicts §5.1.

### 5.3. Negative \(d\) gives forbidden graphs at every scale

Suppose \(d<0\), and fix small \(\rho>0\). Put \(r=\rho^{1/d}\). On \(|z|=r\) choose a point \(z_0\) near a ray of vanishing leading real part of \(G\) with \(\Re G(z_0)=-a\log r\). Thus \(|w(z_0)|\asymp1\) and \(|v(z_0)|\asymp\rho\). Take on a fixed sector the actual logarithm
\[
     L(z)=b\log z-\alpha G(z)+B(1/z)
\]
of \(v\). The rescaled function \(L(z_0+r^{1-n}\zeta)-L(z_0)\) tends on fixed disks to a linear function of nonzero slope as \(r\to\infty\), after choosing one limiting ray. Hence it has a holomorphic inverse over any prescribed fixed disk about zero for large \(r\), with uniformly bounded derivative there, by Rouché's theorem or the inverse function theorem applied on a larger disk.

Choose the integer \(j\) so that \(\log\rho+2\pi i j\) is within bounded distance of \(L(z_0)\). Invert \(L\) on the entire box of log \(v\) with real parts between \(\log\rho-\log2\) and \(\log\rho+\log2\) and arguments on one full turn shifted by \(2\pi j\). The preceding inverse makes \(\log w\) differ by bounded amounts from its value at \(z_0\), with uniformly bounded derivative in log \(v\). Reducing its starting imaginary part by a multiple of \(2\pi\) gives a graph satisfying §4. All removed multiples in both coordinates have size \(O(r^n+\log r)\), polynomial in \(1/\rho\). The joint zeros thus contradict §4.

### 5.4. Zero \(d\) gives a repeated inverse

Suppose \(d=0\). For each large positive integer \(j\) solve on a fixed sector
\[
   a\log z+G(z)+A(1/z)=L+2\pi i j
\]
holomorphically for \(z=z_j(L)\), \(L\) in a fixed disk about zero. Such solutions tend uniformly to infinity. For example rescale \(z=j^{1/n}\zeta\) about one simple nonzero root of the leading equation \(G_n\zeta^n=2\pi i\), divide by \(j\), and apply Rouché and the implicit function theorem. Then
\[
 w=e^L,\qquad
 v=\exp\big(-\alpha L-2\pi i\alpha j+
                   (\alpha A+B)(1/z_j(L))\big).
\]
If \(\alpha\ne1\), pass to a subsequence so \(\exp(-2\pi i\alpha j)\) converges. The pair tends to \((e^L,c e^{-\alpha L})\) with \(c\ne0\). But the sum of the two logarithms on the actual continuation differs from bounded determinations by \(2\pi i[(1-\alpha)j+O(1)]\). The zero identity divided by this growing number of periods therefore gives
\[
               P(f(e^L),f^\#(c e^{-\alpha L}))=0.
\]
This identity extends to every \(L\in\mathbb C\). For irrational \(\alpha\), shifting \(L\) by \(2\pi i\mathbb Z\) gives a dense circle of second arguments before applying \(f^\#\), forcing \(P\equiv0\) by the identity theorem in each variable. For rational \(\alpha=u/h>0\) with positive integers \(u,h\), put \(e^L=t^h\). At \(t=\infty\) the two physical pole orders are \(h,pu\), and at zero they are \(ph,u\). They cannot agree at both ends for \(p\ge2\). This contradicts the [unequal-pole exclusion](two-lift-compatibility.md).

Finally if \(\alpha=1\), the paired periods cancel exactly. On bounded log lifts the true zero identity holds at \((e^L,\exp[-L+(A+B)(1/z_j(L))])\), up to a single fixed sheet choice. If \(A+B\) were nonconstant then for each fixed \(L\) these give infinitely many distinct second arguments accumulating at a finite nonzero value, by holomorphy at zero and finite local multiplicity. The native total would vanish identically in both variables, a contradiction. Thus \(A+B\) is constant, and (3) gives \(wv=\mathrm{const}\) as claimed. The identity propagates back to the original wall arc.

**What this adds.** The complex end can have essential singularities of arbitrary finite exponential order. The conclusion is at the actual incident direction, including exceptional frequencies. In particular for any analytic wall parametrized in the native plane by \(w(t)=t\exp(\sum_{j=-M}^M c_j t^j)\) on \(|t|=1\), with the true lifted branch and a nonconstant log modulus, the zero identity is impossible. The reflected lift is \(v(t)=\overline{w(1/\bar t)}\); at least one lift has an essential singularity at infinity. The test is on the actual inverse branch, not on a guessed parametrization on another sheet.

**Limit.** The proof does not show that every nonalgebraic wall has an isolated punctured end. Analytic continuations with infinitely many branching points, nonisolated ends, or two essential coordinates of infinite order are not covered by (3).


