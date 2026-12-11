# Both logarithmic derivatives are bounded in an unequal exterior sector

Let \(U\) be the continued sound-soft total of a planar obstacle with one prescribed incident traveling plane at \(k>0\). Let \(U^*\) be its reflected conjugate, with the opposite incident plane and the incoming layer. Write
\[
         X=f(w),\qquad Y=f^\#(v),\qquad
         x=\Re g,\quad y=\Re h,\qquad
         g=\log w,\quad h=\log v
\]
for a regular exterior map and its conjugate. We use the exterior branches of both coordinates, allowing arbitrary logarithmic turns from the native solution. In particular these formulas apply to the native Laurent surface with either lifted argument unwrapped.

**Theorem.** Fix \(0<\delta<1\) and \(0<\epsilon<1\). On every holomorphic disk \(|t|<1\) of simultaneous continued zeros \(U=U^*=0\) satisfying
\[
      x>0,\qquad 0<y<(1-\delta)x,\qquad
      \log(1+|\Im g|+|\Im h|)\le C_0+e^{(1-\epsilon)x},
      \tag{1}
\]
there is a uniform bound
\[
         (1-|t|^2)(|g'(t)|+|h'(t)|)\le C.                    \tag{2}
\]
Here \(C\) depends on the fixed obstacle, wave and constants in (1). It suffices in the turn hypothesis to count the absolute value of the **sum** of the two turns from bounded determinations. Interchanging the two coordinates gives the other sector. We require the exterior continuations to be given by physical compact layers and their actual logarithmic periods, as they are on the native Laurent lift. Independent inner continuations of a more general map need not have this property.

**Center-only version.** Suppose \(0<y<(1-\delta)x\) throughout the disk, but assume only \(\log(1+|m(0)|)\le C_0+e^{\alpha x(0)}\) for the sum of turns at its center, with any fixed \(0<\alpha<1\). Then \(|g'(0)|+|h'(0)|\le C\) uniformly. Indeed on a smaller concentric disk of fixed radius depending only on \(\alpha\), Harnack gives \(x\ge(1+\alpha)x(0)/2\). The imaginary increments of both holomorphic logarithms are \(O_\alpha(x(0))\) there by the gradient bounds for positive harmonic functions. This gives (1) for the sum of turns on the smaller disk, with \(\epsilon=1-2\alpha/(1+\alpha)>0\) and enlarged \(C_0\). Apply (2) after rescaling.

## 1. The dominant logarithm

A failure of (2) for \(g\) would give disks parametrized by \(g=g_j+\zeta\) on which \(|\zeta|\) ranges up to radii tending to infinity. For clarity, move the offending point to zero by a disk automorphism and let \(a\) maximize \((1/2-|t|)|g'(t)|\) on the half-disk. With \(d=1/2-|a|\) we have \(|g'|\le2|g'(a)|\) on radius \(d/2\). Cauchy's estimate then gives a univalent disk at \(a\) of radius \(d/32\) covering the disk of radius \(d|g'(a)|/64\) centered at \(g(a)\). This radius tends to infinity. In particular \(x_j=\Re g_j\to\infty\).

On each fixed \(\zeta\)-disk, \(|X|\asymp e^{x_j}\) and \(1+|Y|=O(e^{(1-\delta)x_j})\). The log moduli of the scattered terms are bounded above by
\[
       C(1+\sqrt{|X|(1+|Y|)})+\log(1+|\Im g+\Im h|).
\]
For bounded determinations this is the compact Hankel layer estimate. Near the rim in \(Y\) use the uniform integral bound for the logarithmic singularity against the bounded source density on the regular wall. For a regular analytic wall it follows also by factoring \(f^\#(v)-\bar u\) near the source parameter into that parameter difference times a bounded nonvanishing factor. Each complete turn adds the regular Bessel period. Thus the displayed bound is \(o(e^{x_j})\). A bounded turn in \(\zeta\) achieves a growing incident direction, with log modulus at least \(c e^{x_j}\). This is impossible and proves the estimate for \(g\).

## 2. Rotation of the smaller exterior coordinate

If (2) fails for \(h\), use the same univalent rescaling at points \(a_j\) for \(h\). On the resulting inverse disks
\[
             h=h_j+\zeta,\qquad
             g=g_j+o(1)
 \tag{3}
\]
uniformly on every fixed compact set, with \(h_j=h(a_j)\), \(g_j=g(a_j)\). In fact the inverse images of fixed disks have distance \(O(1/|h'(a_j)|)\) from \(a_j\) in the half-disk, where the already proved bound on \(g'\) is uniform. We have \(y_j=\Re h_j\to\infty\) by positivity, and \(x_j-y_j\to\infty\). Hence
\[
  X/X_j=1+o(1),\qquad Y/Y_j=e^\zeta(1+o(1)),\qquad
  X_j=X(0),\quad Y_j=Y(0)
\]
in the rescaled coordinate. All convergences hold also for derivatives on smaller disks.

Set \(\lambda=k^2/4\), \(R=ik\sqrt{XY}\), \(s=R/(2Y)\), so \(-\lambda X/s=R/2\). Choose a fixed open subdisk after a subsequence where \(|\arg R|<1/10\) modulo \(2\pi\), using the continuous square root and shifting the imaginary center of \(\zeta\) by a bounded amount. The same sector occurs in disks with centers shifted by \(4\pi i\) and \(8\pi i\), since \(R/R(0)=e^{\zeta/2}(1+o(1))\). In them
\[
 K=|R(0)|,\qquad r=|s(0)|\to\infty,\qquad K/r=2|Y_j|\to\infty,
 \qquad |R|\asymp K,\quad |s|\asymp r .
 \tag{4}
\]
The coordinate \(q=\log s\) is regular there and contains disks of fixed radius in its image, since \(q-q(0)=-\zeta/2+o(1)\).

We detail the choice of logarithmic determinations. For a point \(u\) on the physical source wall let
\[
         z_u=k\sqrt{(X-u)(Y-\bar u)}.
\]
On each of the three disks take its local determination
\[
      z_u=-iR(1-u/X)^{1/2}(1-\bar u/Y)^{1/2},
\]
with the two parenthetical roots near one. Its argument is near \(-\pi/2\). The actual unwrapped logarithm of the Hankel argument differs from this bounded determination by \(l\pi i\), \(l\in\mathbb Z\). The same integer applies to both layers and to every source point, by continuous lifting from a common physical exterior base point and connectedness of the source wall. Explicitly the two source logarithms on the far exterior equal the lifted \(\log X,\log Y\) plus the small logarithms of the two parentheses. Their sum determines the logarithm of the Hankel argument. Therefore \(l\) increases by two between consecutive disks. At least one disk has \(l\notin\{0,1\}\). Pass to a subsequence fixing that disk.

Write \(\mu_1,\mu_2\) for the two compact source measures, with constants absorbed so the scattered fields are the integrals of \(H_0^{(1)}\) and \(H_0^{(2)}\) on their actual lifts. Put
\[
        P_a=\int J_0(z_u)\,d\mu_a(u),\qquad
        D_a=\int H_0^{(2)}(z_u)\,d\mu_a(u)
\]
on the chosen bounded determination. Each \(P_a\) is a nonzero regular Bessel wave, since a vanishing measured period would force zero far field and the incident wave cannot vanish on the obstacle. The Hankel logarithm formula gives the two scattered terms on the continued determination exactly as
\[
             S_1=(2-2l)P_1-D_1,\qquad
             S_2=2l P_2+D_2 .                                \tag{5}
\]
Indeed a shift of the argument logarithm by \(\pi i\) subtracts \(2J_0\) from the outgoing Hankel function and adds it to the incoming one. The incoming Hankel terms on the bounded determination satisfy \(|D_a|\le C e^{-cK}\) by the large-argument estimate on the lower half-plane sector.

Since both totals vanish and their incident factors are reciprocal, \(S_1 S_2=1\). At each point of the disk one of \(S_1,S_2\) has modulus at most one, so (5) bounds at least one of \(P_1,P_2\) by a constant. This uses only the nonvanishing integer factors and is uniform in \(l\).

## 3. Angular extraction on a single disk

The regular waves have the exact integral
\[
 P_a(X,Y)=\frac1{2\pi i}\oint
       e^{uY-\lambda X/u}\mathcal H_a(u)\frac{du}{u},\qquad
 \mathcal H_a(u)=
       \int e^{-u\bar b+\lambda b/u}\,d\mu_a(b).
\]
The circle is arbitrary about zero and positively oriented. These symbols are holomorphic on \(\mathbb C^*\), nonzero as functions, and bounded by \(C\exp(C(|u|+|u|^{-1}))\). Taking \(u=se^{i\theta}\), the normalized quantities
\[
  B_a=\sqrt{2\pi R} e^{-R}P_a
    =\sqrt{\frac{R}{2\pi}}\int_{-\pi}^\pi
       e^{-R(1-\cos\theta)}\mathcal H_a(e^{q+i\theta})\,d\theta
 \tag{6}
\]
are bounded by \(e^{Cr}\) by the Gaussian estimate on the real contour. Their product is bounded by \(e^{-cK}\), by (5) and (4).

On a smaller \(q\)-disk of fixed radius, one of \(B_1,B_2\) is bounded throughout by \(e^{-c'K}\), after taking a subsequence. Indeed on a central subdisk the integral mean of one log modulus is at most \(-cK/2\). Choose this subdisk of radius one quarter of the available radius. For each point of that subdisk the concentric-about-that-point disk of twice its radius contains the central subdisk and lies in the available disk. Apply the area submean inequality using \(Cr\) on the remainder. This proves the bound since \(r=o(K)\).

We now use the angular extraction of [the unequal-order Laplace test, §§3–4](unequal-track-laplace-test.md). We spell out why the estimate applies to the present disks. Truncate (6) at a fixed small \(\theta_0\) with error \(O(e^{-c''K})\), so its left side satisfies the smallness hypothesis (7) of that test. Here \(A(q)=\mathcal H_a(e^q)\) is bounded by \(e^{Cr}\) on a fixed larger disk and \(\tau_0=K/R(q)\) is bounded with its first two derivatives on the working disk. The proof of (8)–(11) there requires only these bounds, the sector \(|\arg R|<1/10\), \(|R|\asymp K\) and \(r=o(K)\). With \(N=\lfloor r\rfloor\), its remainder is \(e^{O(N)+Cr}(CN/K)^N\) and the accumulated source terms are bounded by \(e^{O(N)-c_1r\log(K/r)}\). Thus on a still smaller fixed disk
\[
           |\mathcal H_a(e^q)|\le e^{-c_2 r\log(K/r)} .
\]
The final comparison with \(\log r\) in that test is unnecessary. A finite chain of three-circle inequalities in \(q\), using the bound \(e^{Cr}\), gives this same estimate with a smaller positive constant on a full vertical interval of length \(2\pi\) through the disk center. This is a full circle in \(u\) of radius comparable to \(r\). Every fixed Laurent coefficient of \(\mathcal H_a\) is therefore zero by Cauchy's estimate as \(r\to\infty\). This contradicts \(P_a\ne0\) and proves (2).

**Scope.** The second-derivative estimates for the angular extraction are taken on fixed complex neighborhoods after rescaling. An individual path with positive ordered log moduli need not give such neighborhoods. The proof applies to disks, and hence to hyperbolic derivative estimates in any region covered by such disks.
