# Growth for every combination of two measured waves

Consider an arbitrary planar sound-soft obstacle $D\subset B_R$ with $C^2$ boundary and connected exterior, possibly with many components. Scale by the prescribed wavenumber so $k=1$. Use the center of the ball as origin. For two distinct prescribed directions $d_1,d_2$ use the normalized combinations
$$
   P=e^{ic\cdot x}
          \left(A\cos(\tau e\cdot x)+B\frac{\sin(\tau e\cdot x)}{\tau}\right),
   \quad |A|^2+|B|^2=1,\qquad
   \tau=\tfrac12|d_2-d_1|,\quad e=\frac{d_2-d_1}{2\tau},
   \quad c=\tfrac12(d_1+d_2).
$$
Let $U(P)$ be the total field and $F(P)$ its complex far field. All are obtained by taking the same combination of the two original measurements. Set
$$
 \begin{aligned}
     \sigma&=\min_{|A|^2+|B|^2=1}\|F(P)\|_{L^2(S^1)},&
     \kappa&=\min(1,\sigma+|c|),\\
     S&=\max(1,R),& H&=\log(2+1/\kappa),\qquad
     T=S^2+\frac{H}{\log(2+H)} .
 \end{aligned}                                                     \tag{1}
$$
The number $\sigma$ is positive. Otherwise Rellich's lemma forces a nonzero $P$ to vanish on the entire obstacle boundary, impossible since its zeros lie on parallel lines. The minimum is the smaller singular value of the two columns in [the measured combination test](small-scattering-of-a-combination-determines-the-obstacle.md).

**Theorem.** For every nonzero real combination $u$ of the real and imaginary parts of the two total fields the following hold, with absolute constants $C$.

* On every disk $B(p,4r)\subset B_{2S}\setminus D$,
$$
                 \sup_{B(p,2r)}|u|
                    \le \exp(C T^2)\sup_{B(p,r)}|u| .              \tag{2}
$$
* On a circle of radius between $B_0 S$ and $2B_0 S$ the trace has at most $CT$ zeros counting multiplicities. Here $B_0$ is an absolute constant and the circle can depend on $u$. In $B_{2S}\setminus D$,
$$
             \sum_{u(x)=0,\ \nabla u(x)=0}(\operatorname{ord}_x u-1)
                        \le C T .                                \tag{3}
$$
In particular the [total variation bound on all hidden zero arcs](variation-along-all-common-zero-arcs.md) in $B_R$ holds with $CT$ **after any invertible real linear change of the four fields**, with no dependence on its condition number.

This controls every combination, even at opposite incidence, without a lower bound on component size, clearance, or the amplitude inside a chamber. For directions away from opposition, $T=O(S^2)$ uniformly even as the two directions merge. At exact opposition the measured $\sigma$ controls the loss. In particular if $D$ admits a competitor matching both waves and $R$ and its component count are bounded, [the measured combination theorem](small-scattering-of-a-combination-determines-the-obstacle.md) bounds $T$ independently of the directions. The competitor need not satisfy the component count bound.

## 1. Preventing cancellation in the exterior

After positive scaling take $u=\Re U(P)$. Write $a_l$ for the outgoing coefficients of $U(P)-P$ multiplying $H_{|l|}^{(1)}(r)e^{il\theta}$, and $b_l$ for the coefficients of $\Re P$ multiplying $J_{|l|}(r)e^{il\theta}$. With $h=|l|$,
$$
          u_l=\tfrac12(b_l+a_l)H_h^{(1)}
                   +\tfrac12(b_l+\overline{a_{-l}})H_h^{(2)}.     \tag{4}
$$
In particular $u_l=(b_l+\overline{a_{-l}})J_h+(a_l-\overline{a_{-l}})H_h^{(1)}/2$. We have
$$
  |b_l|\le C(1+h),\qquad
  |a_l|\le \exp(C S^2\log(2S))\,\frac{(C S)^h}{h!}.                \tag{5}
$$
The first assertion follows from the plane wave expansion, using the derivative of the direction exponential for the divided difference and the bounded ratio of angle to chord. To check the second, use [estimate (4) for one plane wave and the reciprocity argument](counting-directions-at-one-point.md#1-the-estimates-at-a-point). The double Fourier coefficient of the far field at observation index $l$ and incidence index $s$ is bounded by the right side of (5) with either $h=|l|$ or $h=|s|$. This follows by integrating the one-angle bound, then interchanging incidence and observation with both directions reversed. The conversion from far coefficients to outgoing coefficients has constant modulus. For one incidence derivative sum the double coefficients with weights $|s|$. Through $|s|\le h$ this costs a polynomial factor in $h+1$. For the tail use
$$
          \sum_{p>h}p\,x^p/p!
                    \le x e^x x^h/h!\qquad (x>0).
$$
Enlarging the absolute constants in (5) absorbs both costs. This gives (5) for the normalized sine column too.

Take $Q=\lceil C_1 T\rceil$ for a sufficiently large absolute $C_1$. We claim
$$
               \max_{|l|\le Q+3}|b_l+a_l|
                                      \ge\kappa e^{-100Q}.        \tag{6}
$$
First, for $h\ge Q$, (5) gives $|a_l|\le\kappa e^{-110h}$. Indeed $T\ge S^2$ and $T\log(2+T)\ge c_0 H$ for an absolute $c_0>0$, as seen separately for bounded $H$ and large $H$. Thus $h\log(h/(CeS))$ in the factorial bound absorbs $CS^2\log(2S)+H+110h$ by increasing $C_1$. Here the exponential base in the factorial estimate is Euler's number.

The regular plane coefficients $b_l$, corrected to $\beta_l=(-1)^{|l|}b_l$ at negative indices and unchanged at nonnegative ones, are a sum of four exponentials in the integer $l$. For original direction angles $\phi_j$ their bases are $i e^{-i\phi_j},-i e^{-i\phi_j}$ for $j=1,2$. Indeed the correction changes from $J_{|l|}$ to $J_l$. Repeated bases are allowed. The degree-four monic polynomial with those roots has constant coefficient of modulus one and coefficient sum in modulus at most 16. Its recurrence therefore bounds any preceding term by 16 times the maximum of the next four.

If (6) fails, $|\beta_l|\le2\kappa e^{-100Q}$ for $Q\le l\le Q+3$. Propagate backwards to $-Q$ to obtain $|b_l|\le\kappa e^{-90Q}$ throughout $|l|\le Q$. By the failure of (6) and the tail bound, the whole outgoing sequence then has norm at most $C\kappa e^{-80Q}$ in $\ell^2$, so $\sigma\le C\kappa e^{-80Q}$ by Parseval. Also $|c|\le C\kappa e^{-90Q}$. To see the latter for $c\ne0$ put $v=c/|c|$ and evaluate the following four quantities for $p=\Re P$ at zero,
$$
             (p,\partial_e p,\partial_v p,\partial_e\partial_v p)
                     =(\Re A,\Re B,-|c|\Im A,-|c|\Im B).
$$
Only regular coefficients through order two contribute, and the Euclidean norm of the right side is at least $|c|$. For $c=0$ the estimate is automatic. This contradicts $\kappa\le\sigma+|c|$ for $C_1$ sufficiently large, proving (6).

## 2. A bound at every level

Fix $B_0$ sufficiently large. On $B_0S\le r\le2B_0S$ write $M=\sup |u|$. Pair (4) at an index from (6) with $H_h^{(2)}$ by the radial Wronskian at $3B_0 S/2$. Its modulus is at least $2\kappa e^{-100Q}/(\pi r)$ there. Interior gradient estimates bound $|u_l|+|u_l'|$ by $C M$, and the Hankel recurrence bounds the pairing factor by $\exp(C_{B_0} Q\log(2+Q))$. As $H\le C T\log(2+T)$,
$$
                 M\ge\exp(-C_{B_0} Q\log(2+Q)).                    \tag{7}
$$

We use [the relative estimate of the quadratic circle proof, Sections 2–3](quadratic-crossing-count.md#2-a-relative-bound-near-the-reporting-circle). For clarity, the two changes of scale are as follows.

* Use cutoff $N=\lceil C_2 Q\rceil\ge16\lceil(64S)^2\rceil$. By (5) and (7) the regular coefficients $b_l+\overline{a_{-l}}$ above this cutoff contribute at most $M$ to the sum of absolute values of regular terms and their first derivatives on $2S\le r\le2B_0 S$, even with weights $e^{4\pi h}$. Indeed each term is bounded by $\exp(C S^2\log(2S))(C_{B_0}S/h)^h$ by the Bessel series and recurrence. For large $C_2$, the logarithm of $h/(C_{B_0} S)$ is at least a fixed positive multiple of $\log(2+Q)$ there, so the geometric tail beats (7).
* The low modes propagated together by the radial equation cost at most $e^{C_{B_0}N} M$. On the auxiliary circle $64S$ subtract them in full and subtract the regular continuations of the remaining traces with the radial cutoff of that proof. The derivative bound (9) of that proof only needs the first $16\lceil(64S)^2\rceil$ modes removed. The outgoing tail absorption is unchanged since its starting index is only increased. Hence the forcing bound (10) there is $e^{C_{B_0}'N}M$ here. Its estimate (11) gives the summable outgoing bound on $B_0 S\le r\le2B_0 S$ with angular weights $e^{4\pi h}$.

Thus at each radius of this annulus the complex angular strip $|\Im\theta|\le4\pi$ has bound $e^{C Q}M$. Jensen's formula with angular radii $2\pi,3\pi$ centered at a real point with $|u|=M$ proves the circle assertion. Each sign domain used at an interior singular point either reaches such a circle or costs at least $\pi j_{0,1}^2$ in area by Faber–Krahn. The [alternating planar graph count](quadratic-crossing-count.md#3-the-angular-zero-count) now gives (3). The proof of [the length estimate](variation-along-all-common-zero-arcs.md#1-an-inequality-from-the-field-on-an-enclosing-circle) uses only these singular points when counting transitions of projections along the hidden arcs. Every transformed row is still a real combination, so (3) gives the stated bound on length for any change of coordinates.

For each $a>0$ we also need a bound on the number of connected components of $\{|u|>2a\}$ containing points in $B_{2S}$ with $|u|>10a$. In the reporting annulus choose a point where
$$
                 |u^2-4a^2|\ge c_1(M^2+4a^2).
$$
Indeed there is a point of modulus $M$ and a zero. For the latter use the circular mean value formula on a disk of radius $j_{0,1}$ lying inside the annulus. Apply Jensen to $u^2-4a^2$ at the chosen point using the strip bound. The resulting circle has at most $CQ$ level points. Components reaching it use distinct open arcs. Each remaining component costs an absolute positive amount of area by [the truncation and mean inequality for large values](planar-doubling-along-fluid-paths.md#1-counting-large-values). Therefore the required number of components is at most $C_3 Q$, uniformly in $a$.

## 3. A quantitative version of the rescaling argument

Let $B(p,s)\subset B_{2S}\setminus D$. We claim for $m=\lceil C_4 Q^2\rceil$ with $C_4$ sufficiently large,
$$
     \sup_{B(p,s)} (1-|x-p|/s)^m |u(x)|
                              \le\sup_{B(p,s/4)} |u|.              \tag{8}
$$
This implies (2) by setting $s=4r$. Suppose (8) fails and choose a maximizing point $x_*$ on the left. Then $s/4<r_*=|x_*-p|<s$. Put $\delta=s-r_*$, $\mu=m/\delta$, and take orthonormal coordinates with first unit vector $v_1$ pointing radially inward at $x_*$. Write
$$
      V(X,Y)=\frac{u(x_*+(Xv_1+Yv_2)/\mu)}{u(x_*)},
         \qquad Z=X+iY,\qquad \lambda=1/\mu .
$$
Then $\Delta V=-\lambda^2 V$ and $V(0)=1$, $V_X(0)=-1$, $V_Y(0)=0$ by maximality. Throughout $|Z|\le\sqrt m$,
$$
       |V(X,Y)|\le C e^{-X},\qquad
                   \lambda^2\le 4 S^2/m^2.                       \tag{9}
$$
In fact the disk is inside the original one. The new distance to its boundary divided by $\delta$ is $1+X/m+O(|Z|^2/m^2)$ since $\delta/r_*<3$. Taking the negative $m$th power gives the first bound.

Set $L=\sqrt m/2$ and $g=e^Z(V_X-iV_Y)$. On $|Z|\le L$ we have
$$
       |g|\le C,\qquad
       |\partial_{\bar Z}g|=\tfrac12\lambda^2|e^Z V|\le C\lambda^2 .
$$
Here the first bound follows by the interior gradient estimate on unit disks using (9). Cauchy–Pompeiu on the disk gives
$$
       |g(Z)+1|\le C(|Z|/L+\lambda^2 L)
                                    \quad (|Z|\le L/2).            \tag{10}
$$
Indeed the boundary Cauchy integral changes by at most $C|Z|/L$ from its value at zero, the area integral is at most $C\lambda^2 L$ at either point by integrating inverse distance, and $g(0)=-1$. Since $S^2\le Q\le \sqrt m$, the second error tends uniformly to zero as $C_4$ increases.

Choose an absolute $0<\xi<1/8$ sufficiently small, then $C_4$ large. On $|Z|\le2\xi\sqrt m$ the right side in (10) is below $1/100$. On each horizontal segment
$$
       Y=j\pi,\qquad 1\le j\le \lfloor \xi\sqrt m/\pi\rfloor,
                           \qquad -3\le X\le 1
$$
it follows that $(-1)^j V_X$ lies between $-1.01 e^{-X}$ and $-0.99 e^{-X}$. Also
$$
                    |(-1)^j V-e^{-X}|<0.03 e^{-X}.
$$
For the latter integrate the derivative estimate from $X$ to a fixed large positive $X_0$, using (9) at $X_0$. Choose $X_0$ so $(C+1)e^{-X_0}<0.01 e^{-1}$, then $C_4$ large enough to keep those extended segments in the indicated disk. Thus the marked segments have alternating signs and strictly decreasing moduli, starting above ten.

In physical coordinates the circle of radius $r_*$ about $p$ has $|u|\le a=|u(x_*)|$. Each marked segment starts outside it and crosses once at
$$
             X=\mu r_*-\sqrt{(\mu r_*)^2-Y^2}
                          \le 3Y^2/m<1
$$
in cyclic order. Here $\mu r_*>m/3$. The starts lie in $B_{2S}$, each in a component counted in Section 2 at threshold $2a$. From the start to the crossing each segment meets only that component and then the set where $|u|\le2a$.

Keep an even number $2b$ of consecutive segments, dropping at most one. The partition of their starts by component is noncrossing, since the components lie outside the circle and the segments attach them to the circle without meeting another component. In detail, interlacing classes give disjoint paths joining alternating circle points, impossible on the exterior side by inversion. Each class has a single parity. As in [the planar doubling proof](planar-doubling-along-fluid-paths.md#2-growth-toward-the-edge-of-an-empty-disk), joining consecutive members of each class by chords in linear order gives a forest. Each face inside the disk has a positive even number of boundary edges since these alone change parity. There are at most $b$ faces, hence at most $b-1$ chords, so at least $b+1$ components. This exceeds $C_3 Q$ for $C_4$ sufficiently large, a contradiction. This proves (8) and the theorem. $\square$

**What worked.** Four consecutive incident angular coefficients control all lower ones by a recurrence even at repeated bases. A row canceling all exterior coefficients would force both the measured scattering and the vector $c$ to be small. Counting arbitrary levels by moving the reporting circle avoids needing a uniform bound on the number of angular extrema. Equation (10) gives enough alternating segments on a growing disk for a quantitative doubling bound.

**What did not suffice.** At opposite incidence a real incident projection can vanish identically, so the incident part alone cannot yield (6). The estimate permits large attenuation along long chains of disks and does not by itself exclude a hidden wall. The [checks](check_two_wave_growth.py) verify the coefficient conventions, the incident derivatives and the rescaling identities.
