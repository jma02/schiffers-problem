# Odd dimensions exclude null ends with a divergent second ratio

In the notation of [the general complex infinity theorem](complex-infinity-all-dimensions.md), take odd $n\ge3$ and $d\cdot h\ne0$. The following end of a common zero hypersurface is impossible:
\[
       X/\lambda\to h,\quad |\lambda|\to\infty,\quad h^2=0,\quad
                            |X^2/\lambda|\to\infty .
\]
The obstacle can have several components and the continued kernels can have different square-root signs on different components. Together with the general theorem this treats every **convergent spherical value** of the second ratio. A finite value must be a tangential contact. We do not assume that the path is meromorphic.

## 1. Two scales and the Hankel factors

Use $\xi=d\cdot X$, pick a continuous square root $r^2=X^2$ on a tail, and set
\[
          s=\xi/r,\qquad v=\xi/X^2,\qquad
          \xi=s^2/v,\qquad r=s/v .
\]
Then $|s|\to\infty$, $v\to0$. Locally write $X/\xi=F(s^{-2},\beta)$ with $d\cdot F=1$, $F^2=s^{-2}$, and $\beta$ in a small ball about its limiting value. This is a holomorphic coordinate system by the independence of $d$ and the null vector $h/(d\cdot h)$. Work on $|s|>s_0$, $0<|v|<v_0$, and that ball. Direct source roots are
\[
       r_y=\frac{s}{v}\left(1-2v F\cdot y+v^2 y^2/s^2\right)^{1/2}.
\]
The parenthetical root is near one uniformly. Relative to these roots the actual signs on each component are fixed along the tail. All distances are nonzero throughout the product. Since $r_y-r$ extends holomorphically through $v=0$ with size $O(|s|)$, the finite half-integer Hankel formula gives
\[
 \begin{split}
 U&=E+A L+B/L,\qquad U^*=E^{-1}+C/L+D L,\\
 E&=e^{ik\xi},\qquad L=e^{ikr}.
 \end{split}                                                     \tag{1}
\]
The coefficients $A,B,C,D$ are holomorphic through $v=0$, vanish there to order at least $(n-1)/2$, and are bounded by $\exp(C_0|s|)$ on slightly smaller products. Indeed each integrand is an exponential of $\pm ik(r_y-r)$ times a polynomial in $1/r_y$ beginning at that order. The same exponential bound holds for the first derivatives on smaller products. The incident factors give, at all joint zeros,
\[
        |\Im\xi|\le C_1 |s/v|,\qquad
        \operatorname{dist}(\arg\xi,\pi\mathbb Z)\le C_2/|s| .       \tag{2}
\]

## 2. Eliminate the rapid radial factor

We need a holomorphic function $H(s,v,\beta)$ extending through $v=0$, vanishing on the joint hypersurface part, with $\log^+|H|\le C|s|$ and $H(s,0,\beta)$ not identically zero. When both scattered layers have one radial sign each and the signs are opposite, just use their product minus one. For arbitrary signs we also use the dependence of the two differentials on any common hypersurface.

At a joint zero $T=L^2$ solves
\[
             P(T)=AD\,T^2+(AC+BD-1)T+BC=0.                          \tag{3}
\]
On a common hypersurface $dU\wedge dU^*=0$, first at smooth points and then by continuity. Substitute for $E,E^{-1}$ using (1) and multiply each differential by $L$. Thus $T$ also annuls the $ds\wedge dv$ coefficient of
\[
 \begin{split}
 &\big[(dA+ikA(dr-d\xi))T+dB-ikB(dr+d\xi)\big]\\
 &\qquad{}\wedge
 \big[(dD+ikD(dr+d\xi))T+dC-ikC(dr-d\xi)\big].
 \end{split}                                                       \tag{4}
\]
Here the derivatives can hold $\beta$ fixed. Take the coefficient in the coframe $(ds/v,dv/v^2)$, so it is a polynomial $Q(T)$ with holomorphic coefficients through $v=0$. In that coframe $dr=(1,-s)$, $d\xi=(2s,-s^2)$.

Remove all factors of $T$ from $P$ that divide it identically. If the remainder is constant in $T$, use that coefficient, which is $-1$ at $v=0$. Otherwise the resultant of the remainder and $Q$ is not identically zero. To check this fix generic $(s,\beta)$ where the first nontrivial Taylor coefficients in $v$ of all nonidentically zero functions among $A,B,C,D$ are nonzero. In the coframe above the two derivative components of such a coefficient function are $O(v)$ times that function, for fixed generic $(s,\beta)$. This holds by differentiating its expansion with the generic order of vanishing.

If $BC$ is not identically zero there is a small root $T\sim BC$. At that root the two brackets of (4), divided respectively by $B,C$, tend to $-ik(dr+d\xi)$ and $-ik(dr-d\xi)$ in the coframe. If $AD$ is not identically zero there is a large root $T\sim1/(AD)$. Divide instead by $AT,DT$ to get limits $ik(dr-d\xi)$ and $ik(dr+d\xi)$. These are all the roots retained from (3). In both cases the determinant is nonzero since the determinant of $dr,d\xi$ is $s^2$. Thus the resultant is nontrivial. Its coefficients obey the required growth bound by the finite polynomial formula. Divide off the largest common power of $v$ in its Taylor series. This preserves the bound on smaller products by the maximum principle on a fixed $v$-circle. The resulting $H$ has all the stated properties.

## 3. A volume estimate near the small variable

On $|s|\asymp R$ put $\tau=s/R$ and $b=(\tau,\beta)$. Work on nested, fixed annuli and companion balls, for example with the innermost annulus $1\le|\tau|\le2$. Use $\omega$ for Euclidean complex area forms as in the [general theorem](complex-infinity-all-dimensions.md). Write $Z$ for the reduced hypersurface part of the common zeros on $v\ne0$. On smaller products we have
\[
 \begin{split}
 \int_{Z,\,|v|<v_1}(\omega_b+\omega_v)^{n-1}&\le C R,\\
 \int_{Z,\,|v|<2\delta}\omega_b^{n-1}
                &\le C R/\log(1/\delta),\qquad 0<2\delta\ll v_1.
 \end{split}                                                       \tag{5}
\]
Indeed the first bound holds for the entire divisor of $H$ on a fixed smaller product by scaled subharmonic compactness and Poincaré–Lelong, as in §3 of the general theorem. To supply a lower bound somewhere in a fixed compact part of the enlarged scaled chart, take a nonzero Laurent coefficient in $s$ of $H(s,0,\beta_0)$ at one fixed companion $\beta_0$. The same compactness argument on the base alone gives
\[
                 \int \log^- |H(R\tau,0,\beta)|\,dV_b\le CR.
\]
Jensen in $v$ now gives the second bound by integrating the number of roots over $b$. Each root within $2\delta$ costs at least $\log(v_1/(2\delta))$ in Jensen's formula. The exceptional bases with zero central value form a null set. Vertical components have zero projected volume.

For each fixed sufficiently large $R$, $Z$ stays away from $v=0$ on compact base patches. Otherwise take a cluster point there. A local irreducible hypersurface germ of $H=0$ through the point contains an open piece of $Z$, by finite local decomposition and equal dimension. No component germ is contained in $v=0$ since $H(s,0,\beta)$ is not identically zero. By the identity theorem on the irreducible germ off $v=0$ both identities hold there. Cut by generic linear sections and parametrize a curve approaching the point with $v$ nonconstant. On this curve $\xi=s^2/v$ has a pole, hence takes arbitrarily large pure imaginary values. This contradicts (2) since $|s|$ is large throughout. This separation may depend on $R$. It suffices for the cutoff integrations below.

## 4. Controlling change of scale on the hypersurface

On each of the two sectors in (2) put $w=R\log(\pm\xi)$, using the sign giving an argument near zero. Then $|\Im w|\le C$ on $Z$. Separating the two sectors costs no boundary term since the joint locus avoids their edges. We claim on the smaller base chart
\[
 \int_{Z,\,|v|<\delta}\omega_w\wedge\omega_b^{n-2}
       \le \frac{C R}{\log(1/\delta)}+O_\delta(1/R).                   \tag{6}
\]
Use $i\partial\bar\partial(\Im w)^2=\omega_w$ and a cutoff $\chi(b)\chi_0(v/\delta)$, supported in a larger base patch and $|v|<2\delta$, equal to one on the inner product. The integration current is closed on the support by the separation just proved. Moving the derivatives to the cutoff gives an upper bound
\[
 C\int_{Z,\,|v|<2\delta}\omega_b^{n-1}
  +C\delta^{-2}\int_{Z,\,\delta<|v|<2\delta}\omega_v\wedge\omega_b^{n-2}.
\]
The mixed derivatives are bounded by the same two forms by the quadratic inequality. In the second term use
\[
                     dv/v=2d\tau/\tau-dw/R.
\]
Consequently the second term is at most $CR/\log(1/\delta)$ by (5), plus $C R^{-2}$ times the integral of $\omega_w\wedge\omega_b^{n-2}$ on the enlarged cutoff annulus. That integral is $O_\delta(R)$ by the same integration by parts with a fixed larger cutoff for this $\delta$, now using the first bound of (5) directly. This proves (6). The constants outside the remainder are independent of small $\delta$.

In coordinates $(b,w)$ the ordinary hypersurface volume on this region is thus at most $C R/\log(1/\delta)+O_\delta(1/R)$, by (5) and (6). The coordinate change is one-to-one on each sector since
\[
                           v=\pm R^2\tau^2 e^{-w/R}.
\]
At points in the innermost base patch and $|v|<\delta/4$ there is a fixed positive ball radius in $(b,w)$ on which the analytic set is closed relative to the ball and the estimate applies on its enlargement. Indeed keep the base in a slightly larger patch, the factor $|\tau/\tau_{\rm center}|^2$ below two, and use the inverse formula and bounded imaginary part of $w$. The branch cut for the log is far outside these balls. All base enlargements in (5)–(6) can be made at the outset.

Choose centers with real parts of $w$ separated by more than twice this radius. Volume monotonicity in the disjoint balls bounds their number on either sign by $C R/\log(1/\delta)+O_\delta(1/R)$. A maximal such collection covers the attained real parts by intervals of bounded length. Dividing by $R$, the total length of a cover for the **attained values of $\log|\xi|$** on $R\le|s|\le2R$ in the smaller region is at most
\[
                      C/\log(1/\delta)+O_\delta(R^{-2}).             \tag{7}
\]

## 5. The path forces a longer interval

Fix $\delta$ small and start sufficiently far along the path that $|v|<\delta/4$, the companion lies in the innermost ball and $|s|$ stays above a fixed large dyadic threshold. Stop at the first subsequent hitting of $|s|=2^j$. By continuity, the values of $\log|\xi|$ cover an interval of length at least $2j\log 2-O_\delta(1)$ since $|\xi|=|s|^2/|v|$. On the other hand summing (7) up to this first hit gives a cover of length at most $Cj/\log(1/\delta)+O_\delta(1)$. Taking $\delta$ sufficiently small and then $j$ large is a contradiction.

The proof uses both the hypersurface condition in (4) and the polynomial half-integer Hankel formula in (1). It does not establish convergence of the second ratio or guarantee an accessible end.
