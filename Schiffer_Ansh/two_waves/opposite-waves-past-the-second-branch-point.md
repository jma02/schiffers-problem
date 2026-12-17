# Opposite waves past the second branch point

**Theorem.** Let $D$ be a planar sound-soft Jordan obstacle with rational exterior map $f$ regular and one-to-one on the closed unit exterior on the sphere. Suppose $f$ has simple poles at infinity and zero, with leading coefficient $a$ and residue $b_1$, respectively. If $|b_1|>|a|$, then for every $k>0$ and every $d\in S^1$, equality of the full complex far fields at $d,-d$ with those of any bounded $C^2$ sound-soft competitor with connected exterior implies equality of the obstacles.

Together with the [smaller residue theorem](opposites-at-zero.md), [nonparallel theorem](two-nonparallel-waves-for-every-simple-center.md) and [return to infinity](returning-to-infinity-for-rational-exteriors.md), this gives **all pairs of distinct directions** for a rational exterior with at most a simple pole at zero whenever the modulus of the residue differs from that of the leading coefficient. In the [equal case](opposite-waves-for-equal-pole-moduli.md) there is still an exceptional opposite pair.

Put $c=a/\bar b_1$. By [the earlier larger residue theorem for opposite waves](opposites-with-large-residue.md) we need only the line $\sqrt c\,\bar d\in\mathbb R$, where we use complex unit directions. Our main task is to compare the two signs at that line. One projected pole lies beyond the second branch point of the angular substitution. We keep track of the contribution from that branch point by introducing a variable coefficient in front of a second integral.

## 1. Reduction to the two projections on the real axis

Assume a distinct match. Use the notation of Sections 1–2 of the earlier larger residue theorem,
$$
 \begin{gathered}
   X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)},\qquad
   T^2=-\lambda XY,\qquad s=T/X,\qquad \lambda=k^2/4,\\
   \alpha=ik\bar d/2,\quad\beta=ikd/2,\quad\sigma=c\alpha,\quad\gamma=\beta/c,
   \qquad h=\alpha/s,\quad j=-\sigma s/\lambda,\quad
         hj=c\bar d^2=r^2,\qquad r=\sqrt{|c|}\in(0,1).
 \end{gathered}
$$
Section 1 there applies unchanged. The omitted angle argument uses only the strict size inequality, and the two spectral points $\alpha,\gamma$ are distinct. We get fixed lifts near $t=u=0$, with comparable $|X|,|Y|$ at the all-scale centers. Every initial limiting ratio at either of the successive half-turns has $|h|,|j|\le1$ by the dominant residue test. Use the circles and positive $T$ sequences of Section 2 of the [nonparallel larger residue proof](large-residue-at-zero.md), using a sign with neither $h$ nor $j$ equal to one in the limit. Such a sign exists since $r<1$.

We verify that $h=j$ at the initial and actual limits. When neither argument is $\pm1$ and $h\ne j$, the two projections
$$
                       p(h),\ p(j),\qquad p(w)=1-(w+1/w)/2
$$
are distinct. If the arguments are real, give them both positive sign. The nearer negative projection is isolated and the opposite field is regular along the segment to it. If nonreal, the two projections have opposite imaginary parts when both moduli are less than one. When one modulus is one, that projection lies in $(0,2)$ and the other is nonreal. Use a nonreal projection and compare with the nonzero field $W=U_+-\overline{U_-}$ with canceled incident terms, as in the earlier opposite wave theorem. It supplies an integral on **each** fixed determination by [the second integral proposition](the-second-integral-when-the-angular-amplitude-vanishes.md). The segment misses both possible branch points $2,-2$. All these strict separations persist for sufficiently close actual limits. Thus the single pole comparison of Section 3 of the nonparallel larger residue proof, including its lifted negative ray convention, excludes these cases.

If one argument is $\pm1$ at the initial limit, use the sign making it $-1$ to fix the circle. This sign has a regular saddle and isolated spectral poles, both at angles away from zero. On the resulting fixed determination choose a ray of $T$ sufficiently close to positive real as follows. The finitely many possible limits in the circle are zeros of that sign's nonzero saddle amplitude, by the Gaussian estimate. For the opposite sign let $w$ be the argument near one. Avoid the finitely many ray directions giving $\Re(Tp(w))=0$ at a possible limit with $w\ne1$. Proper projection gives a sequence on this ray.

If $w\ne1$ at the actual limit, the other argument of this sign stays strictly inside its circle and separated in modulus from one. For $|w|>1$ a strictly dominant swept residue is impossible. In the strict deficit case the pole is separated in angle from the saddle (a real $w>1$ would give strict excess), and the angular estimate applies as in Section 1 of [the fixed lift proof](fixed-lifts-with-shared-poles.md). For $|w|<1$ no crossing is needed, and for $|w|=1$ the pole allows an outward bulge. The projection near zero is isolated and the opposite field regular along its segment, a contradiction. If $w=1$, the retained sign gives a real limiting scaled Hermite root, using the determination of $\sqrt{2T}$ on this ray. Equivalently one can now take the positive ray. Indeed if the exceptional ratio is the limit on a tilted ray, take a small circle enclosing this zero alone of the retained amplitude, with nonzero amplitude on its circumference. For all sufficiently large $|T|$ in the connecting sector the angular estimate excludes side zeros there. Proper projection from one such point gives a sequence with this same limit on the positive ray. The single pole at the saddle is then impossible by [the shifted Gaussian calculation (4)](equal-residue-at-zero.md). This excludes the exceptional initial limits.

Thus $h=j$ initially. In the small circles near these limits both moduli are strictly less than one. For the actual limits the preceding argument with real or nonreal unequal arguments applies directly. In the nonreal case the choice of $W$ needs no uniform margin as the actual limit approaches the initial one. We now have two positive sequences with $s\to s_*$ and $s_*^2=-\lambda/c$, the two limits having opposite signs on successive determinations with the same limiting log ratio before the sign change.

On either fixed sequence choose the sign giving $h=j=r$ at the limit, and name its field the first field. The other is the second field. Put
$$
                 N=2T,\qquad y=\log(s/s_*),\qquad
                 b_*=\tfrac12(r+1/r)-1>0,\qquad L_*=2+b_* .
$$
The two fields have coincident projections within each field, at $-b_*$ and $L_*$ respectively. Their angular amplitudes are regular at the saddle. By Sections 3–4 of the nonparallel larger residue proof, applied to the **negative** projection with the second field as regular comparison, there is a common formal root $y=O(N^{-1})$ and a formal displacement from the original diagonal $X=P(Y)=cY+\Delta(Y)$,
$$
 \begin{aligned}
 b=X-P(Y)&=C-\frac{\gamma C}{cD_0}\Delta'
    +\left(\frac{\gamma^2 C^2}{2c^2D_0^2}
        +\frac{\alpha\gamma C}{c^2D_0^3}\right)\Delta''
          +o(|Y|^{-m-2}),\\
 D_0&=\alpha-\gamma,\qquad D_0 C\in2\pi i\mathbb Z .                        \tag{1}
 \end{aligned}
$$
Here the constants refer to the first sign, $\Delta=\delta_0+d_mY^{-m}+O(Y^{-m-1})$, $d_m\ne0$. The simple scaled root is the central Hermite root, so the formal series in $N^{-1/2}$ for $y$ uses only integer powers of $N^{-1}$. Indeed the unscaled moment polynomials involve only $N^{-1}$ and $y$, and the unique solution with $\sqrt N y\to0$ is invariant under changing the sign of $N^{-1/2}$.

## 2. The two paths around the branch point

Use the finite angular integrals in [Sections 2–4 of the angular comparison](different-poles-of-the-two-angular-integrals.md). In notation local to the proof write
$$
       U^\pm(N,y),\ V^\pm(N,y)
          =\sqrt{N/\pi}\int_0^{Le^{\pm i\delta}}
                e^{-Np} B(p,y)\,\frac{dp}{\sqrt p} .                       \tag{2}
$$
Use the first and second angular amplitudes respectively in $B$ as in (4) of that comparison, with the untranslated exponent as in (4) of the nonparallel larger residue proof. The labels $\pm$ on integrals refer to upper and lower paths, independently of the incidence signs. Choose $L>L_*$ slightly larger and $\delta>0$ sufficiently small that $L\cos\delta>L_*$. The straight paths are regular including for small $y$. The first integrand has only the branch point $2$ inside the narrow wedge after leaving zero. The second has in addition the two projections near $L_*$ on separate angular branches. In fact the angular singularities of its differential are the horizontal simple pole, and a vertical pole with a logarithmically bounded remainder. There are no other finite nonzero singularities of the spectral amplitudes on continuation.

Beyond $2$, continue each differential from above and below that point. Subtract the lower from the upper, set $x=p-2$ and use this difference as the integrand of new integrals $H^\pm,K^\pm$ for $U,V$ respectively, with the same normalization $\sqrt{N/\pi}$ and weight $e^{-Nx}$. Take straight paths in $x$ of angles $\pm\delta$ from zero to length $L-2$. Near zero these integrands before the exponential and normalization are $x^{-1/2}$ times holomorphic functions of $x,y$. Indeed the angular variables near $\theta=\pm\pi$ are analytic in $\sqrt x$, and continuation around $2$ switches the sign of $\sqrt x$. Subtraction leaves the odd powers starting at exponent $-1$ in that square root. $H$ has no further singularity on the positive path. $K$ may have the two singularities near $x=b_*$.

Put $g=e^{-2N}$. For large real positive $N$ and $y=O(1/N)$ we have, with some fixed $\epsilon>0$,
$$
 \begin{aligned}
       U^+-U^-&=gH^-+O(e^{-(L_*+\epsilon)N}),\\
       V^+-V^-&=gK^-+J+O(e^{-(L_*+\epsilon)N}),\\
       H^+-H^-&=O(e^{-(b_*+\epsilon)N}),\\
       K^+-K^-&=O(N^M e^{-b_* N}),\qquad J=O(N^M e^{-L_*N}) .              \tag{3}
 \end{aligned}
$$
The exponent $M$ can change for any fixed number of $y$ derivatives. The estimates persist in a small sector with $\Re N$ in the exponential rates, reducing the strict margins. In the second line $J$ is the change of the **upper continuation** across the later pair of poles, including a short slit from its vertical pole.

To verify (3), deform each original path to the positive segment as far as $2$, a vanishing semicircle, then the corresponding translated straight path from $2$. Endpoints can be joined at real parts strictly greater than $L_*$ with fixed margin by decreasing $\delta$. The integrable square root gives no small circle term. Keep the upper integrand beyond $2$ but move its path down to the lower path. For $U$ only an outer arc is needed. For $V$ this encloses the two projected singularities of the upper continuation. Do the deformation separately for the two inverse angular branches. This gives $J$, leaving the difference of the upper and lower integrands on the lower path. The last two estimates follow by the same contour closure, using the simple poles and integrable logarithmic bounds. Differentiation on disks of radius a fixed multiple of $1/|N|$ costs polynomial factors only.

More precisely, up to a nonzero constant factor,
$$
                   J=\sqrt N e^{-N}\mathcal J(X,Y),                        \tag{4}
$$
up to the outer error in (3). The solution $\mathcal J$ is (10) of the nonparallel larger residue proof for the **second** sign. In particular, writing $\alpha_2=-\alpha,\ \gamma_2=-\gamma,\ \beta_2=-\beta,\ \sigma_2=-\sigma$,
$$
       \mathcal J=e^{\alpha_2 X+\beta_2Y}
              -e^{(\alpha_2-\gamma_2)\delta_0+\gamma_2X+\sigma_2Y}
              +\mathcal R .
$$
To see the relative minus sign, the two halves of the angular integral have opposite orientations in the spectral coordinate. After the upper bypass they are still on separate inverse branches of $p=1-(w+1/w)/2$ near $L_*$, one near $-r$, the other near $-1/r$. Each retains its orientation in the continued differential, so their residues enter with opposite signs. Both residues are fixed under continuation by (4) of that proof, including the sign change already made in the vertical differential. The remainder is the integral along the banks of a fixed short spectral slit going in the direction of increasing real $p$ at $y=0$. This choice and the proof of (11) there give for bounded $b=X-P(Y)$
$$
         |(\partial_X-\gamma_2)^l\mathcal R|
            \le C_l |e^{\gamma_2 X+\sigma_2Y}|
                               (1+\log|N|)|N|^{-l-1}.                     \tag{5}
$$
The opposite inverse branches are regular on these short pieces since $L_*>2$. Thus the earlier branch point has affected the $gK^-$ term, but does not enter the local estimate (5).

## 3. Separating the two contributions

Here we need exponential accuracy. To avoid any division by an exponentially small function we introduce, on either path, the central implicit root $\eta^\pm(z)$ of
$$
                  U^\pm(N,\eta^\pm(z))+z H^\pm(N,\eta^\pm(z))=0 .
$$
Here $\eta^\pm(z)$ is a **log ratio**, so it is substituted for $y$ in the integrals. Define
$$
  E^\pm(z)=V^\pm(N,\eta^\pm(z))+zK^\pm(N,\eta^\pm(z))
               =\sum_{l\ge0} E_l^\pm z^l .                              \tag{6}
$$
These functions exist on a disk $|z|\le |N|^{-M_0}$ with polynomial bounds, for some fixed $M_0$. Indeed the unperturbed root is simple on the scaled disk with derivative in $y$ bounded below by an inverse power, by the Hermite estimate. The integrals and their fixed derivatives have polynomial bounds there. Rouché on a sufficiently small polynomial radius about the unperturbed root gives the claim, with the root still $O(1/N)$. All these statements apply on closed subsectors of the respective integration half-planes.

For fixed $l$ the coefficients $E_l^\pm$ have a common formal Laurent expansion in **integer** powers of $N^{-1}$ with finitely many negative powers. This follows by implicit differentiation at zero, since all four moment series and the central root have that property. A zero formal expansion has the following consequences on the positive ray, decreasing $\epsilon$ if necessary,
$$
 \begin{array}{ll}
   E_0^\pm=O(e^{-(L_*+\epsilon)N}) &\text{always},\\
   E_l^\pm=O(e^{-(b_*+\epsilon)N}) &\text{if the formal coefficient
                           series vanishes},\quad l\ge1 .
 \end{array}                                                            \tag{7}
$$
The first line follows by the common formal root and the exponential root estimate (8) in the angular comparison, since the paths have length $L$. We include details for the second. After implicit differentiation each coefficient is a rational expression in finitely many derivatives of the four integrals at the unperturbed root. Its only nonconstant denominators are powers of $U_y^\pm$. Approximate by the first $m'$ moments of each, and use the simple scaled root of the truncated $U$ series. With $\tau=N^{-1/2}$ and $|\tau|\le d/\sqrt{m'}$, multiply the resulting expression by a fixed power of $\tau$ to remove polynomial losses. The result is uniformly bounded and holomorphic, by (6)–(7) of the angular comparison and the lower bound for the scaled derivative. For $H,K$ this uses just the ordinary Taylor bounds for their holomorphic numerators after removing $x^{-1/2}$. When the formal series is zero the truncated expression after scaling vanishes to order at least $2m'-O_l(1)$, since the first omitted moment starts at that order up to fixed derivative and scaling losses. Hence it is exponentially small in $m'$ on the disk of half the radius.

Take $m'$ a small fixed multiple of $|N|$ rounded down. The contour estimate (9) there bounds the difference from the actual expression by a polynomial times
$$
                 e^{-c_0|N|}+e^{-(L-2)\Re(N e^{\pm i\delta})}
$$
on each closed subsector of $|\arg N\pm\delta|<\pi/2$. The first constant $c_0>0$ is independent of the subsector. This follows on smaller scaled disks also for the derivatives by Cauchy's estimate, then for the implicit root by simplicity, and finally for the rational expression by the polynomial denominator bounds. As in the [derivative comparison](two-poles-with-the-same-angular-projection.md), multiply by $\exp(L' N e^{\pm i\delta})$ for $L'<L-2$ with $L'\cos\delta>b_*$. The maximum principle on sectors with edges sufficiently close to the two half-plane edges gives the second line of (7). No estimate uniform in $l$ is needed.

At $z=0$ equations (3) and root simplicity give
$$
     E_0^+-E_0^-=\sum_{l\ge1}g^l E_l^-+J(N,\eta^+(0))
                                      +O(e^{-(L_*+\epsilon)N}).           \tag{8}
$$
Indeed $\eta^+(0)$ equals $\eta^-(g)$ to the indicated accuracy, up to polynomial factors absorbed by reducing the margin. More generally for any fixed $l\ge1$,
$$
 E_l^+-E_l^-=(l+1)gE_{l+1}^-+O(N^{M_l}(g^2+e^{-b_*N})).                   \tag{9}
$$
To check this, on a smaller polynomial disk compare $E^+(z)$ with $E^-(z+g)$. The two root equations differ by at most a polynomial times $e^{-(b_*+\epsilon)N}$ by (3), and the two simple roots by the same bound with polynomial loss. The error from the last line of (3), including $z(K^+-K^-)$, is at most polynomial times $e^{-b_*N}$. Cauchy's estimate on the polynomial disk gives this bound for each fixed coefficient. Expanding the translate gives (9), since that disk also bounds the Taylor remainder by a polynomial times $g^2$.

By (7)–(8) and $L_*>2$, $E_1^-$ is exponentially small, so its formal series is zero. We distinguish three cases.

* If $b_*<2$, (7) for $l=1$ and $g^2=e^{-4N}$ make the entire sum in (8) exponentially smaller than $e^{-L_* N}$. This also holds for $J$.
* If $b_*>2$, apply (9) inductively. Whenever $E_l$ has zero series, (7) and (9) imply that $E_{l+1}^-$ is exponentially small after division of the identity by $g$. This proves vanishing of each required series. Take a fixed integer $m_0$ with $2(m_0+1)>L_*$. Use (7) through $m_0$ and the polynomial disk bound for the tail starting at $m_0+1$. Again $J$ is exponentially smaller than $e^{-L_*N}$.
* If $b_*=2$, (8) instead gives
$$
                    e^{4N}J(N,\eta^+(0))=-E_2^-+O(e^{-\epsilon N}).         \tag{10}
$$
Here $E_2^-$ has only integer powers in its expansion. We settle this coincidence below.

## 4. The second displacement equation

First verify the required estimate for $\mathcal J$ on the original diagonal. On matching determinations substitute its convergent log ratio $y_{\rm d}(1/N)$ into $V^\pm$. The saddle series vanishes by the exact diagonal identity. The finite integration lemma of Section 4 of the nonparallel larger residue proof gives $V^\pm=O(e^{-(L_*+\epsilon)\Re N})$ on a small sector. The same deformation (3) there and the crude estimate for $J$ show that $K^-$ on that graph has zero formal series. Apply the finite integration lemma to it on the shorter path of length $L-2$, using the holomorphic numerator after extracting $x^{-1/2}$. Thus $gK^-$ has the same strict bound, and so does $J$ on the diagonal. The changes from matching to actual determinations contribute only holomorphic spectral germs at the two poles by smallness of their traces. They make no local jump in the last contour deformation. We may therefore use precisely the same $\mathcal J$ in (4) on the two graphs.

Write $E=\alpha_2P(Y)+\beta_2Y$. The estimate just obtained and (5) give, for the function
$$
 r_2(b,Y)=e^{-\gamma_2 b-E}
                    (e^{\alpha_2 X+\beta_2 Y}-\mathcal J(X,Y)),
$$
the bounds $r_2(0,Y)=1+O(e^{-c_1|Y|})$ and
$\partial_b^l r_2=O_l((1+\log|Y|)|Y|^{-l-1})$ for $l\ge1$ on bounded $b$ disks. Indeed $E=(1-L_*)N+O(1)$ at bounded displacement. These are exactly the hypotheses for equations (5)–(7) of the [displacement calculation](opposites-at-zero.md), since $\mathcal J$ solves the mixed equation and $\alpha_2\ne\gamma_2$. In particular $r_2$ has an expansion through order $|Y|^{-m-2}$ with remainder $O(|Y|^{-m-3}\log|Y|)$, consisting of integer powers, uniformly on bounded $b$ disks. This uses only the diagonal and derivative bounds, before imposing any second zero.

When $b_*=2$, substitute $y=\eta^+(0)$, the first field's central root on the upper path. Its series in $1/N$ gives integer-power expansions of $b$, $1/Y$ and $E-(1-L_*)N$. By (4) the left side of (10) is therefore $\sqrt N$ times an expansion through order $N^{-m-2}$ in integer powers, with error $o(N^{-m-2})$ inside that factor. The right side has only integer powers. Uniqueness of expansions in $N^{-1/2}$ forces every half-integer coefficient through this order to vanish. Thus in this case too
$$
                          e^{-E}\mathcal J=o(N^{-m-2})
$$
on the central root. In the other two cases we already have exponential smallness.

Consequently (8) of the displacement calculation gives (1) for the same formal displacement with both $\alpha,\gamma$ negated. Subtraction reverses just the term $\alpha\gamma C\Delta''/(c^2D_0^3)$, forcing $C=0$. The negative projection comparison for the first sign now gives agreement with the exact diagonal to all orders by the nonzero derivative of $e^{\alpha b}-e^{\gamma b}$ at zero. This last step only needs the original negative projection estimate and its matching version.

Apply this argument to both successive half-turns. Section 5 of the nonparallel larger residue proof applies without change. Both pole ratios are strictly inside the respective saddle circles. The longer integration arcs give exponential decay on the two real tails of the diagonal on the actual determinations, the half-plane argument gives exact vanishing there, and the simple central Hermite root gives equality of the two local graphs. This forces $t=u$ back on the original off-rim arc, a contradiction.

**What worked.** In (8) the earlier branch point produces an analytic translation by $e^{-2N}$. The shorter integrals let us control its coefficients through the distance to the later pole. At the coincident rate the square-root factor in a residue separates it from the integer powers of the translated implicit equation. [Checks](check_past_two.py) test the translation and the three possible rate comparisons.

**Scope.** The strict size inequality keeps both projected poles away from the branch points at the limiting diagonal. At equality on the exceptional line the projection itself occurs at a branch point, so the local calculation (4) requires a different argument.
