# Two opposite incident directions for planar rational exteriors

**Theorem.** Let the exterior of a planar sound-soft obstacle $D$ be the image of $|w|>1$ under
$$
     f(w)=aw+b+\sum_{j=1}^N\frac{c_j}{w-p_j},\qquad ac_j\ne0,\qquad
                 0<|p_j|<1,\qquad p_j\ne p_l\ (j\ne l).                    \tag{1}
$$
Assume the map is regular and injective on the closed exterior in the sphere. Fix $k>0$ and $d\in S^1$. For any bounded admissible sound-soft competitor $D'$ with $C^2$ boundary and connected exterior,
$$
       u^\infty_D(\hat x,\pm d)=u^\infty_{D'}(\hat x,\pm d)
                  \quad(\hat x\in S^1,\ \text{both signs})
                 \quad\Longrightarrow\quad D'=D.                          \tag{2}
$$

Combined with [the nonparallel theorem](any-number-of-nonzero-simple-poles.md), **every two distinct prescribed directions suffice for (1)**. There is no bound on $N\ge1$ and no rationality or continuation hypothesis on $D'$. The result concerns the stated class of planar true obstacles.

The two opposite waves give a nonzero difference of fields with the incident terms exactly canceled. We will show that a proposed competing wall forces two different integral representations of this difference to have zero amplitude. The two representations correspond to successive choices of sign of a square root, with the turns of both variables retained. Together they force the difference itself to vanish.

## 1. Reaching two successive choices of sign

If (2) fails, a reached off-rim arc exists by the last-exit, contact and interior continuation arguments in [the paired cusp proof](paired-cusps-of-a-common-zero-curve.md). Take the irreducible complex curve through that arc for the two fields and their conjugates on the product of covering disks. All the one-wave arguments apply to this same curve. Indeed the additional holomorphic identities hold on the irreducible component by continuation from the real arc.

Write $A(t)=f(1/t)-f(1)$, $B(u)=\overline{f(\bar u)-f(1)}$, $X=A(t)$, $Y=B(u)$ in the characteristic coordinates translated at the base point. Put $\alpha=ik\bar d/2$, $\beta=ikd/2$, $\lambda=k^2/4$, so $\alpha\beta=-\lambda$. Normalize the total fields $U_+,U_-$ by the constant incident phases at the base point, giving incident terms $e^{\pm(\alpha X+\beta Y)}$. The function
$$
                               W=U_+-\overline{U_-}                       \tag{3}
$$
on the real plane is continued from its real analytic germ. It vanishes on our curve and has zero incident term. It is nonzero as a solution. Otherwise the scattered part of $U_+$ would be both outgoing and incoming. The two radiation conditions and Rellich uniqueness give zero scattered field in the exterior, impossible for Dirichlet data since the plane never vanishes.

By [the fixed pair theorem](one-wave-paired-lifts.md) and [Section 4 of the all-scale comparison](affine-comparison-on-every-scale.md), there are fixed lifts of $t=0$ and $u=\bar p_j$ whose height measures $\mu,\nu$ on the parameter disk have nonzero common part. Write $Z,V$ for the global holomorphic half-plane coordinates of these lifts. Both $X,Y$ have simple poles here. On those lifts put
$$
 \begin{gathered}
       z=\log X,\quad v=\log Y,\quad L=\log\lambda+i\pi,\\
       h=\log 2+(z+v+L)/2,\qquad x=(v-z+L)/2,\\
       T_n=(-1)^n e^h,\qquad s_n=(-1)^n e^x .
 \end{gathered}                                                            \tag{4}
$$
Thus $s_nX=-\lambda Y/s_n=T_n/2$. We use $T_n$ near the positive ray when $\Im h$ is near $\pi n$.

We explain why the common densities of $\mu,\nu$ agree here even though the earlier [equal-density theorem](equal-densities-at-two-growing-coordinates.md) was stated for nonparallel directions. Take any finite positive differentiation ratio $q=d\mu/d\nu$ as in the all-scale comparison. If $q>1$, then $|Y|=o(|X|)$ at the centers and throughout the component (2) there with fixed large radius. We have $z-z_c=q(v-v_c)+o(1)$, with the projected estimate for $v$. Choose a shift of $v$ at which $|\Re(\alpha X)|\ge|\alpha X|/2$ as in Section 4 there. The growing sign is impossible. Indeed the logarithm of the remaining field after subtracting the plane costs at most
$$
                     C(1+R+\sqrt{|X|}+|Y|+\sqrt{|XY|})=o(|X|),
$$
where $R=\Re V_c$ and the turns cost $O(R)$. The extra $|Y|$ term allows the subtracted vertical incident trace. This proves $q\le1$ almost everywhere on the common part.

If $q<1$ on a set of positive common measure, the number $c=(1-q)/(1+q)$ is in $(0,1)$ at a differentiation point. This is exactly the input to Section 1 of the equal-density proof after its use of the paired cusp inequality. The positive weighted area there uses only the two singular measures. Its remaining Sections 2–3 concern just one measured field. More explicitly, at these two lifts the horizontal trace is $e^{\alpha X}$ plus a small trace and the vertical trace is small, by [the continuation formula](rational-exteriors-and-algebraic-arcs.md). The angular amplitude in (4)–(5) of the equal-density proof has just the pole term $\alpha/(e^w-\alpha)$ from this field. The exponentially small exceptional area and the moving potential estimate (11) there thus contradict the same positive weighted area for $0<c<1$. No second pole or second direction enters that argument. This proves $q=1$ on the common part.

Now apply the all-scale comparison with $q=1$ and fixed radius $80$. We have $\Re h_c=R+o(R)$, $\Im h_c=o(R)$, $x_c=o(R)$, and throughout its restricted component
$$
                         x=x_c+o(1),\qquad h-h_c=V-V_c+o(1).
$$
Also $\Re x_c$ is bounded below. Otherwise $|Y|=o(|X|)$ on a subsequence and the same fixed-radius rotation of the growing sign just used is impossible. Taking $p=h$ in (3) of that comparison gives a vertical line within real displacement one of $h_c$ on which every value inside the half-radius disk occurs. Choose on it two points with imaginary parts $\pi n,\pi(n+1)$ nearest to $\Im h_c$, both inside the disk. The integer $n$ may depend on $R$.

We record why this supplies the following stronger information. For **one fixed pair of consecutive integers** $m=n,n+1$, there exist two sequences, allowed to be different, on our curve with
$$
              \Im h=\pi m,\qquad T_m\longrightarrow+\infty,\qquad
                           x\longrightarrow x_{0,m}\in\mathbb C .          \tag{5}
$$
Pass to a subsequence of centers on which $e^{x_c}$ tends to a nonzero finite value or to infinity. Apply Sections 2–3 of [the ordinary pole proof](every-ordinary-pole-requires-a-finite-coordinate.md) separately at both points. For clarity, those sections start from a point with a bounded lower bound on $\Re x$, upper bound $2R/100$, and $|x|+|m|=O(R^2)$, all true here. For odd $m$ take $h_1=h-i\pi$, $x_1=x-i\pi$ there, which gives the same physical coordinates and changes the sign of both exponentials in (4) defining $T_m,s_m$. One incident sign with $\Re(\alpha/s_m)\le0$ in the finite limiting sense, or any sign in the infinite case, gives the small angular integral (5) of that proof. The circle selection uses just this one amplitude and its nonzero pole residue. Thus the side of a disk of fixed small radius about the initial logarithmic ratio contains no common zero while the real part of $h$ increases in a thin strip about the chosen phase. Proper projection of the normalized component inside the cylinder then supplies points above the whole strip. These steps use the extra directions of the earlier proof only for the lower bound on $\Re x$, supplied independently here. Fix one sufficiently large center for which both circles work. Let the real part increase to infinity and use compactness in each closed ratio disk. This gives (5) before the final contradiction of that earlier proof.

## 2. One incident pole and a field with no incident term

Fix either integer $m$ in (5) and abbreviate $T=T_m$, $s=s_m$, $x_0=x_{0,m}$, $s_0=(-1)^m e^{x_0}$, $y=x-x_0$. Thus $s=s_0 e^y$ and $y\to0$. For $W$ both traces $F(X),G(Y)$ are small on the chosen ends, meaning bounded by $C e^{C\sqrt{|X|}}$ and $C e^{C\sqrt{|Y|}}$ respectively on bounded angular intervals. This follows by cancellation of the horizontal incident terms and the small vertical traces at the additional pole. Write $W_0$ for the anchor value. On the logarithmic plane put
$$
 \begin{aligned}
 \mathcal F(w)&=\int_0^\infty e^{-e^w p}\,dF(p),&
 \mathcal G(w)&=\int_0^\infty e^{-e^{L-w}p}\,dG(p),\\
 D_m(x)&=W_0+\mathcal F(x-i\pi m)+\mathcal G(x+i\pi m).
 \end{aligned}                                                             \tag{6}
$$
Use the fixed accesses followed by terminal rays of lifted angles $-\Im w$ and $\Im w-\Im L$, respectively. The functions are entire in $w$ by rotation of rays and convergence on overlapping sectors. The differentials on compact prefixes are interpreted along the continued parameter as in (13) of [the trace proof](rational-exteriors-and-algebraic-arcs.md). By (4), $\Im z=\pi m-\Im x$ and $\Im v=\pi m+\Im x-\Im L$ at (5). This explains the two different shifts in (6).

**Claim.** The sequence (5) implies $D_m\equiv0$.

Suppose otherwise. For small fixed $\theta_0>0$ write the normalized angular integral for an amplitude $D$ as
$$
              I_D(T,y)=\sqrt{\frac{T}{2\pi}}\int_{-\theta_0}^{\theta_0}
                  e^{-T(1-\cos\theta)}D(x_0+y+i\theta)\,d\theta .
$$
By (14) of the trace proof, $I_{D_m}=O(e^{-cT})$ since $W$ vanishes. For an incident sign $a=\alpha$ or $-\alpha$ the corresponding amplitude is an entire function plus
$$
                                \frac{a}{(-1)^m e^x-a}.                   \tag{7}
$$
Indeed separate the trace $e^{aX}-1$ with vertical datum zero. Its contribution to the solution is exactly
$$
   \frac1{2\pi i}\oint e^{\zeta X-\lambda Y/\zeta}
                  \frac{a}{\zeta-a}\frac{d\zeta}{\zeta}                    \tag{8}
$$
on a circle enclosing $0,a$. This is (15) of the trace proof. The rest has two small traces. Whenever the contour can pass through $\zeta=s e^{i\theta}$ near zero angle and retain a strict exponential gap on the rest, the signed amplitude $D_a$ likewise has $I_{D_a}=O(e^{-cT})$.

We use this consequence of [the comparison of two angular integrals](different-poles-of-the-two-angular-integrals.md). If a sign admissible in this sense has
$$
                    p_a=1-\tfrac12(a/s_0+s_0/a)\notin\{0,2\},
               \qquad [0,p_a]\ \text{avoids }2,                            \tag{9}
$$
then the two small integral estimates for $D_a$ and a nonzero entire $D_m$ are impossible. Here the interval means the complex straight segment. We specify the application and the negative real ray convention.

* In Sections 2–4 of that comparison use $D_a$ as the first amplitude and $D_m$ as the second. Under $v'=1-\cos\theta$, the paired numerator in (4) there for $D_m$ is holomorphic along every segment missing $2$ with the determination continued from zero. Indeed $D_m$ is entire and the only finite branch values of the inverse cosine in this variable are $0,2$, with the initial branch at zero removed by summing the two values. For (7), exactly one of the two values contributes a nonzero simple residue at $p_a$, since $p_a\ne0,2$. Thus there is no second pole to avoid.
* Both amplitudes have finite orders at $x_0$. The scaled Hermite root comparison (6)–(7) there and the exponential estimate (8) along the two sides of the segment apply. The latter only uses a tube about each segment and consistent square roots. If $p_a<0$ is real, take the two lifted angles $\phi=\pi\pm\delta$, with argument of $T$ near $-\pi$ for both auxiliary integrals. In the derivation of (9) there, $S=T e^{i\phi}$ has small argument and the first integration segment has $Tv'$ positive real **with argument zero**. The factors $\sqrt T$, $\sqrt{v'}$ are continued using these opposite arguments. Thus the same Taylor polynomials in $\tau=T^{-1/2}$ and the same estimate (7) are used on both sides. The latter estimate holds on the full small $\tau$ disk. This removes the restriction to $(-\pi,\pi)$ for the auxiliary angles. The physical sequence has only positive $T$ throughout.
* The final contour difference for the second amplitude is just the exponentially small outer arc. For the first there is the additional residue at $p_a(y)$ with log modulus $-|p_a||T|+O(\sqrt{|T|}+\log|T|)$ on the test ray. Taking both segments slightly longer than $|p_a|$ gives the contradiction exactly as in (10) there.

Here are the choices covering all ratios except a pole exactly at the saddle.

1. If $|s_0|>|\alpha|$, use the original circle of radius $|s|$. Either sign is allowed. When $\alpha/s_0$ is nonreal the two $p_a$ are nonreal. Otherwise choose $a/s_0>0$, giving $p_a<0$.
2. If $|s_0|=|\alpha|$ and $\alpha/s_0$ is nonreal, either sign gives $0<p_a<2$. A small outward bulge around the pole angle encloses it and leaves the strict gap since that angle stays away from zero.
3. If $|s_0|<|\alpha|$ and $\alpha/s_0$ is nonreal, choose $\Re(a/s_0)\le0$. The contour may bulge around the pole angle by a bounded factor, keeping the real exponent strictly below $T$ there as in Section 1 of the comparison proof. Here $p_a$ is nonreal.
4. If $|s_0|<|\alpha|$ and $\alpha/s_0$ is real, take $a/s_0>1$. Moving the circle in (8) down to $|s|$ crosses the pole, contributing $e^{T(a/s+s/a)/2}$. Its modulus exceeds $e^{(1+c)T}$ for some fixed $c>0$ eventually. The remaining circle and the small-trace contribution are $O(e^T)$, by the fixed separation from the circle and (14) of the trace proof. Thus the measured field cannot vanish.

In the second case the two signed pole positions can coincide after the cosine substitution. Using the entire amplitude of (3) as the other comparison is what allows this case.

**The pole at the saddle.** It remains to consider $s_0=a$ for one sign. The opposite sign has its pole near angle $\pi$ and yields an analytic amplitude near the saddle with exponentially small normalized integral. This amplitude is not identically zero because it has a pole elsewhere. By Section 2 of the comparison proof,
$$
                        \sqrt T\,y\longrightarrow b\in\mathbb R            \tag{10}
$$
on a subsequence. To recall the reality assertion, for amplitude order $l$ at the limiting point, the moment expansion first forces $l>0$ and $\sqrt T\,y$ bounded. Any limit is a zero of the real Hermite polynomial with generating function $\exp(bt-t^2/2)$. Its zeros are real and simple by orthogonality with the positive weight $e^{-b^2/2}$ on the real line, obtained by integration by parts of the Gaussian derivatives. Indeed multiplying by the product of the real sign-changing factors would otherwise give a nonzero integral against a polynomial of degree less than $l$.

In (8) choose $\zeta=s\exp(A_*/\sqrt T+i\theta)$ with fixed $A_*>|b|+2$, so the pole is inside. Divide (8) by $e^T$ and set $l'=\sqrt T\,\theta$. The limit is
$$
     \frac{1}{2\pi}\int_{\mathbb R}
              \frac{\exp((A_*+i l')^2/2)}{A_*+b+i l'}\,dl'
            =\frac1{\sqrt{2\pi}}\int_0^\infty e^{-bt-t^2/2}\,dt>0 .       \tag{11}
$$
Indeed the exponent before subtraction of $T$ is $T\cosh(A_*/\sqrt T+i\theta)$. Its real part after subtraction is bounded by $C-c(l')^2$ for $|\theta|\le\pi$. The factor $a/(\sqrt T(\zeta-a))$ stays bounded by the radial gap and converges to the displayed reciprocal. This proves convergence by domination. For the equality integrate $e^{-t(A_*+b+i l')}$ over positive $t$ and use the Gaussian Fourier integral. The part of the field from the small traces is $O(e^T/\sqrt T)$ by (14) of the trace proof. This contradicts the zero in this last case as well, proving the claim.

## 3. Why two consecutive vanishing amplitudes are impossible

The two functions in (6) use the same trace accesses for both sequences. The limiting ratios in (5) may differ. Since $D_n$ and $D_{n+1}$ vanish identically as entire functions, substituting $x+i\pi$ into $D_{n+1}$ and subtracting $D_n(x)$ proves that $\mathcal G$ has period $2\pi i$. Substitution of $x-i\pi$ proves the same for $\mathcal F$. Thus there are single-valued holomorphic functions $P,Q$ on $\mathbb C\setminus\{0\}$ with
$$
            P(e^w)=\mathcal F(w),\qquad Q(e^w)=\mathcal G(w),\qquad
                      W_0+P(\zeta)+Q(\zeta)=0 .                            \tag{12}
$$

Fix any sufficiently large terminal $X,Y$ in the two specified lifts. Define
$$
 \begin{aligned}
  P_X(\zeta)&=e^{\zeta X}
           \left(P(\zeta)-\int_0^X e^{-\zeta p}\,dF(p)\right),\\
  Q_Y(\zeta)&=e^{-\lambda Y/\zeta}
           \left(Q(\zeta)-\int_0^Y e^{\lambda p/\zeta}\,dG(p)\right).
 \end{aligned}
$$
The finite paths end on the specified determinations. We have
$$
          P_X(\zeta)=O_X(1/|\zeta|)\quad(\zeta\to\infty),\qquad
          Q_Y(\zeta)=O_Y(|\zeta|)\quad(\zeta\to0) .                         \tag{13}
$$
Here uniformity around the whole circle is essential. For the first estimate choose a unit $\omega$ with $\Re(\zeta\omega)\ge|\zeta|/2$ and the angle between $\omega$ and $-X$ at least $\pi/4$. This is possible since the permissible arc before that exclusion has length $2\pi/3$. The ray $p=X+t\omega$ stays at distance at least $c(|X|+t)$ from zero. Take it from the terminal determination of $X$, so its angles differ from the initial angle by at most $\pi$. The initial segment to $X$ followed by this ray computes $P(\zeta)$ because the terminal direction is within $\pi/3$ of a decaying direction $-\arg\zeta$ on a suitable lift. Indeed rotate at infinity inside the decay sector to the exact ray on that lift and deform in the lifted exterior, with the fixed compact access unchanged. By periodicity in (12) this choice gives the very same $P(\zeta)$. Therefore
$$
           P_X(\zeta)=\int_0^\infty e^{-t\zeta\omega}F'(X+t\omega)\omega\,dt .
$$
The trace derivative has bound $C_X e^{C_X\sqrt t}$ by Cauchy's estimate on this bounded angular range. This proves the first assertion of (13). Replacing $\zeta$ by $-\lambda/\zeta$ and using the vertical trace gives the second.

Finally use the finite contour formula (5) of [the trace proof](rational-exteriors-and-algebraic-arcs.md) with the kernel represented by its circle integral. Substitution of (12) gives
$$
        W(X,Y)=-\frac1{2\pi i}\oint
             \big(e^{-\lambda Y/\zeta}P_X(\zeta)
                    +e^{\zeta X}Q_Y(\zeta)\big)\frac{d\zeta}{\zeta}.
$$
Both differentials are single-valued holomorphic on the punctured plane. Take the first circle to infinity and the second to zero. Both integrals vanish by (13). Thus $W=0$ on a product of open sets, hence identically by continuation, contrary to (3). This proves (2).

**What worked.** The second prescribed wave supplies a nonzero solution with no incident term. A missing incident pole in one integral makes the comparison possible even when two signed poles would coincide after a change of variable. The two consecutive angular determinations then force single-valued transforms, which let both tail integrals close exactly.

**Where this stops.** This construction uses the opposite wave in (3). The reduction in Section 1 still assumes the rational true exterior (1) and the planar geometry. It imposes no such parametrization on the competitor.

[Checks](check_consecutive_saddles.py) test the lifted signs, admissible pole positions, the coalescing Gaussian integral and the tail ray choices. They check identities and estimates used in the proof.
