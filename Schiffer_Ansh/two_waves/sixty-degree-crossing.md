# A curvature test for two prescribed waves at a 60-degree crossing

Let two bounded planar sound-soft obstacles have connected exteriors. Suppose their walls meet on the frontier of the unbounded common exterior and the acute angle between their tangent lines is $\pi/3$. Take coordinates centered at the crossing so that one ray of the first wall is tangent to angle $0$ and one ray of the second to $\pi/3$. Orient both curves away from the crossing along these rays. Write $K_1,K_2$ for the **signed** curvatures there, with counterclockwise turning positive. Primes are derivatives in the respective oriented arclengths.

**Theorem.** If the complete far fields agree at wavenumber $k>0$ for two distinct prescribed incident directions, then, for $u=-2K_1$,

$$
\begin{aligned}
 K_2&=u/2,\\
 K_1''+K_2''&=-\sqrt3\,u(K_1'+K_2'),\\
 u(K_1''-K_2'')&=6u^4+4k^2u^2+
     (11u^2+2k^2)(K_2'-K_1')/\sqrt3 .
\end{aligned}
\tag{1}
$$

In particular, once the first wall and the crossing are given, the other wall's curvature and its first two derivatives are fixed by this test. Indeed eliminating $K_2''$ gives

$$
 (8u^2+2k^2)K_2'=
 2\sqrt3\,uK_1''+(14u^2+2k^2)K_1'
       -\sqrt3(6u^4+4k^2u^2).
$$

If $K_1'=K_2'=0$ and $u\ne0$, one additionally needs

$$
 K_1''=-K_2''=3u^3+2k^2u,\qquad
 K_2'''-K_1'''=\frac{45\sqrt3}{2}u^2(u^2+k^2)>0.
\tag{2}
$$

Thus the unsigned curvatures must both have strict local maxima. **If each arc is locally symmetric about its own normal line and at least one curvature is nonzero, any two distinct plane waves distinguish the obstacles.** Indeed the signed curvature on each such arc is even in arclength at the crossing, contradicting (1) or (2). No global symmetry, convexity, enclosure radius or restriction on other components is needed.

For analytic arcs the proof uses only local regularity and the four independent real solutions from [the right-angle proof, Section 5](orthogonal-crossing.md). The same applies to initially $C^2$ arcs using [analyticity at exposed crossings](../scratchpad2/transverse-crossing-descent.md) under the matching assumption. The first curvature relation in (1) was already obtained for one incident wave in [the earlier angle test](../scratchpad/planar-lenses.md).

## 1. Two orders of the boundary equations

Work with a conformal chart $F$ at zero having $F(0)=0$ and $F'(0)=1$, carrying the real axis to the first wall. Write $F'(w)=\sum_{r\ge1} a_r w^{r-1}$. As in the [right-angle normalization](orthogonal-crossing.md), a real change of parameter $w\mapsto w+t w^r$ affects the angular error of the second ray in order $r-1$ by $-t\sin((r-1)\pi/3)$. Thus we can arrange the second ray to have angle

$$
 \pi/3+e_3\rho^3+e_6\rho^6+O(\rho^7),\qquad \rho=|w|,
$$

and impose $\Re a_4=0$ at the unused step. All calculations are through finite degree.

Each independent solution has leading harmonic of order a positive multiple of three. The leading space at each order is one-dimensional, so successive cancellations give four distinct orders $n$. Multiply the solution by a scalar to give leading term $w^n-v^n$, with $v=\bar w$ on the physical plane. Put $\omega=e^{-2\pi i/3}$ and $\tau=-k^2/4$. For the equation $U_{wv}=\tau F'(w)\overline{F'(\bar v)}U$ the integration rule is

$$
 w^a v^b\longmapsto
 \frac{\tau a_r\bar a_s}{(a+r)(b+s)}w^{a+r}v^{b+s},
 \qquad r,s\ge1.
\tag{3}
$$

At degree $d=n+M$ divide the second straight-ray trace by $e^{id\pi/3}$ and subtract the first. A monomial $w^a v^b$ contributes $\omega^b-1$. For $3\nmid d$ cancel both traces by subtracting

$$
 (1-\beta)w^d+\beta v^d,\qquad
 \beta=(\omega^b-1)/(\omega^d-1)
$$

from each monomial. At $3\mid d$ pure powers have zero trace difference. Let $E_M$ be the remaining difference computed from (3). Provided all earlier angular deviations vanish, the necessary equation is

$$
 E_M+2in e^{-iM\pi/3} e_M=0
 \qquad (M=3,6).
\tag{4}
$$

The second term is the angular derivative of the leading harmonic times the change of angle. At $M=3$, (3) gives

$$
 E_3=\frac{\tau n}{2(n+1)(n+2)}
       \big((\omega-1)a_2+(\omega+2)\bar a_2\big).
$$

Two different orders in (4) force $e_3=0$ and vanishing of the parentheses. Write

$$
 a_2=u e^{-i\pi/6},\quad a_3=(V+iW)e^{-i\pi/3},\quad
 a_4=i m,\quad a_5=(r+i j)e^{-2i\pi/3}
\tag{5}
$$

with all six parameters real. At degree $n+3$ one can now subtract $(w^{n+3}+v^{n+3})/2$ per monomial to enforce both traces. An arbitrary remaining multiple of $w^{n+3}-v^{n+3}$ contributes zero at $n+6$ by the identity for $E_3$ with order $n+3$.

Set $D_1=(n+1)(n+5)$ and $D_2=(n+2)(n+4)$. Iterating (3) gives

$$
 \frac{E_6}{i\sqrt3\, n\tau}
 =\frac{8r}{5D_1}-\frac{mu}{2D_2}
     +\frac{\tau(2V+u^2/2)}{D_1D_2}.
\tag{6}
$$

For details, in the term with one integration the index pairs $(5,1),(1,5)$ give the first fraction and $(4,2),(2,4)$ give the second. The pair $(3,3)$ vanishes since both powers are multiples of three. With two integrations the index lists $(1,3)$ paired with $(1,1)$ and their interchange, including both orders of $(1,3)$, give $2\tau V/(D_1D_2)$. The remaining lists $(2,2)$ paired with $(1,1)$ in both directions and all permutations of $(1,2)$ paired with $(1,2)$ give $\tau u^2/(2D_1D_2)$. With three integrations all indices are one. This is the constant-potential radial correction and contributes zero. The [exact symbolic check](check_sixty_degree_crossing.py) implements (3) with the two pure-power subtractions and verifies (6) for variable $n$.

After multiplication by $D_1D_2/n$, (4) is a polynomial of degree at most two in $n(n+6)$ since $D_1=n(n+6)+5$ and $D_2=n(n+6)+8$. Three distinct orders suffice to force the polynomial to vanish. Hence

$$
 e_6=0,\qquad 16r=5mu,\qquad
 \frac32 mu+\tau(2V+u^2/2)=0 .
\tag{7}
$$

## 2. Returning to curvatures

For either ray angle $\theta=0,\pi/3$, the curve $F(te^{i\theta})$ has the physical wall's derivatives through degree five by the normalization and $e_3=0$. Define

$$
 H(t)+iT(t)=\log F'(te^{i\theta})
$$

with logarithm zero at the origin. Its speed is $e^H$ and tangent angle $\theta+T$. Thus $K=e^{-H}T_t$ and arclength differentiation is $e^{-H}\partial_t$. In particular at zero

$$
 K'=T_{tt}-H_t T_t,\qquad
 K''=T_{ttt}-3H_tT_{tt}+(2H_t^2-H_{tt})T_t .
$$

Substituting (5) gives $K_1=-u/2,\ K_2=u/2$ and

$$
\begin{aligned}
 K_1'&=W-\sqrt3 V+3\sqrt3 u^2/4,\\
 K_2'&=W+\sqrt3 V-3\sqrt3 u^2/4,\\
 K_1''+K_2''&=-\sqrt3\,u(K_1'+K_2'),\\
 m&=-u^3/2-\frac{11u}{12\sqrt3}(K_2'-K_1')
          +(K_1''-K_2'')/12 .
\end{aligned}
$$

The last equality of (7) now gives (1). When both first derivatives vanish, $W=0$ and $V=3u^2/4$. One more arclength differentiation, with the factor $e^{-3H}$ restored in the formula for $K''$ before differentiating, gives

$$
 K_2'''-K_1'''=\sqrt3(60mu+24r+45u^4/2).
$$

For $u\ne0$, (7) gives $m=k^2u/3$ and $r=5mu/16$. These yield (2). The same symbolic check verifies these arclength identities independently of the trace calculation.

**What worked.** At relative order six a quadratic polynomial has to vanish at four distinct values. This imposes two additional restrictions on the shapes and determines a sign at stationary curvature.

**What remains.** These are necessary conditions. The curvature derivatives at an asymmetric crossing can satisfy (1) and (2). A full classification of the curve germs would require further arguments. The calculation does not cover disjoint walls or tangencies.
