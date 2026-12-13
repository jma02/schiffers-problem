# When two walls meeting at 60 degrees must both be straight

Consider two planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Their walls cross at a point of the boundary of the unbounded common exterior. Suppose the acute angle between the tangents is $\pi/3$. Fix $k>0$ and any two distinct incident directions, including opposite directions.

**Theorem.** Suppose the full complex far fields agree for each of these two waves. Either of the following hypotheses implies that **both walls are straight near the crossing**.

1. One wall is straight near the crossing.
2. Near the crossing, each wall is invariant under reflection in its own normal line at the crossing.

In particular, if either hypothesis holds and one wall bends arbitrarily close to the crossing, the two waves distinguish the obstacles. This includes symmetric arcs at which the curvatures vanish to arbitrarily high finite orders. If at least one tangent supports its entire obstacle, or one of the two marked boundary components is real analytic along its entire length, the straight alternative is impossible as well.

The earlier [curvature test](sixty-degree-crossing.md) suffices in case 2 if a curvature is nonzero. We address the remaining orders here. The [symbolic check](check_flat_sixty.py) verifies the rational identities below for variable indices.

## 1. Four orders of vanishing

By [analytic continuation at a transverse crossing](../scratchpad2/transverse-crossing-descent.md) the wall arcs are analytic and the fields extend across the crossing to vanish on both arcs. The real and imaginary parts of the two fields form four independent real solutions in a disk, by [the independence argument in Section 5](orthogonal-crossing.md). The leading homogeneous term of each nonzero solution is harmonic and vanishes on both tangents. With the tangents at angles $0$ and $\alpha=\pi/3$, this term is a multiple of $r^n\sin(n\theta)$ with $3\mid n$, $n>0$. Successively cancelling leading terms gives solutions with **four distinct** such orders $n$.

Use the signed distance $r$ from the crossing, positive along the chosen side of each tangent, to write the arcs as

$$
 r e^{ia(r)},\qquad r e^{i(\alpha+b(r))},\qquad
 a(r)=\sum_{j\ge1}a_jr^j,\qquad b(r)=\sum_{j\ge1}b_jr^j .
$$

This parameter is analytic since the squared distance in arclength is the squared arclength times a positive analytic factor equal to one at zero. Normal reflection sends $r$ to $-r$ and reverses the angular error. Thus in case 2 both series are odd.

Suppose some coefficient is nonzero, and let $s$ be the first such index on either arc. In case 1 take the first arc straight. Equation (1) of the [curvature test](sixty-degree-crossing.md) gives $K_2=K_2'=K_2''=0$ there since $K_1=K_1'=K_1''=0$ and $k>0$. Thus $s\ge4$ by integrating the tangent angle and then the unit tangent. In case 2 the same test gives $K_1=K_2=0$, so $s\ge3$ is odd.

## 2. The trace equations

Put $\tau=-k^2/4$ and write $(x)_j=x(x+1)\cdots(x+j-1)$, with $(x)_0=1$. For an order $n$ normalize the leading sine coefficient to one. The solution has expansion

$$
 \sum_{L\ge0}R_{n+L}(r)
 \big[C_L\cos((n+L)\theta)+S_L\sin((n+L)\theta)\big],
 \quad C_0=0,\quad S_0=1,
 \quad R_d(r)=r^d\sum_{i\ge0}\frac{\tau^i r^{2i}}{i!(d+1)_i}.
 \tag{1}
$$

Indeed the Laplacian on a term of radial order $d+2i$ and angular order $d$ gives the factor $4i(d+i)$ and lowers the radial order by two. Only finite Taylor expansions are used. Re-expand each trace in the triangular basis $R_{n+L}$. In multiplying by a power $r^j$, the coefficient of $R_{d+j+2i}$ in $r^j R_d$ is $\tau^i P_i(d,j)$, where for the indices $0\le i\le3$ used below

$$
 P_i(d,j)=\frac{(j)_i}{i!(d+1)_i(d+j+i)_i}.
 \tag{2}
$$

To verify (2), substitute in the coefficient identity
$\sum_{l=0}^i P_l(d,j)/((i-l)!(d+j+2l+1)_{i-l})=1/(i!(d+1)_i)$ for $i=0,1,2,3$.

At shift $L>0$ the first trace determines $C_L$. Divide the second trace by $\cos(n\alpha)=\pm1$. It determines $S_L$ when $3\nmid L$. At a multiple $m$ of three, subtract $(-1)^m$ times the first trace from the divided second trace. Both unknowns disappear. Call this difference the compatibility equation at $m$. For computing later equations we set the free $S_m$ to zero.

Here is why that choice is legitimate. We proceed in increasing order of the multiples of three, proving that every earlier compatibility equation is an identity for **all** positive $n$ divisible by three. A free $S_l$ at an earlier positive multiple $l$ contributes a multiple of the same normalized recursion starting at $n+l$, by linearity of the traces. At $m$ its equation is the one at $m-l$ for that shifted order, up to the factor $\cos(l\alpha)$. It therefore contributes zero. This argument only requires the identities strictly before the equation under consideration.

A term of degree $p$ in the angular coefficients with indices $j_1,\ldots,j_p$ can appear only at shifts $j_1+\cdots+j_p+2i$, $i\ge0$. This follows by Taylor expansion of (1), since radial multiplication adds only even corrections and solving the two trace equations preserves the shift. In particular such a shift is at least $ps$.

The linear part of the compatibility equation at $m$, divided by $n$, is

$$
 \sum_{i:\ m-2i\ge s}
 \tau^i P_i(n,m-2i)\big(b_{m-2i}-(-1)^m a_{m-2i}\big)=0 .
 \tag{3}
$$

We use (3) only when the nonlinear terms vanish. If the only differences yet to be determined are at $i=0,\ldots,p$ with $p\le2$, they all vanish. Indeed the denominator of $P_i$ apart from $i!$ is
$\prod_{l=1}^i (X+l(m-l))$ with $X=n(n+m)$. Clearing the common denominator gives a polynomial of degree at most $p$ at four distinct roots. The summands have distinct degrees and nonzero multipliers since $k>0$ and $m-2i\ge s$. Hence the equation holds identically for all orders.

In case 1 let $m_0$ be the first multiple of three of the same parity as $s$ with $m_0\ge s$. Then $m_0\le s+4$ and $m_0<2s$ (for $s=4$, $m_0=6$). All equations through $m_0$ are linear and the preceding argument applies to each in turn. It gives $b_s=0$, a contradiction. This proves case 1.

## 3. The first useful even equation

In case 2 choose $h\in\{1,2,3\}$ so that $3\mid s+h$, and put $M=2s+2h$. We claim

$$
 b_j=-a_j\quad (j\text{ odd},\ s\le j\le M-3).
 \tag{4}
$$

An odd shift can involve only an odd number of angular coefficients. Thus every odd equation before $M$ is linear as long as its shift is below $3s$. Consecutive odd multiples of three differ by six, so (3) determines at most three new differences at each step, starting with the first such multiple at or above $s$. An even equation below $2s$ is automatic. The only possible even multiple of three in $[2s,M)$ is $2s$ when $3\mid s$. There the leading sine has no quadratic term, and the only first correction that could contribute is $C_s\cos((n+s)\theta)$ since $S_s=0$. Its angular derivative vanishes at both tangent angles.

For $s=3$ the last odd shift $9$ equals $3s$. Its cubic part can use only the coefficient of index three, without radial corrections. We already have $b_3=-a_3$, $C_3=-na_3$ and $S_3=C_6=S_6=0$. The cubic term of the leading sine reverses sign on the second trace after division by $\cos(n\alpha)$. The term from $C_3$ times the squared angular error also reverses sign since $\cos(3\alpha)=-1$. Both cancel in the difference at $9$. This completes the induction proving (4) and the earlier identities.

At $M$ only the quadratic terms can contribute. Indeed $M<4s$ except for $s=3$, $M=12$. In that case a quartic term would use four shifts of three with no radial corrections. All intermediate shifts are multiples of three, where the free sine coefficients are zero. The leading sine has no fourth-order term, the cosines at shifts three and nine have zero odd angular derivatives on the tangents, and $C_6=0$.

For odd $L$ in $[s,M-s]$ the linear contributions to the coefficients in (1) are

$$
 C_L^{(1)}=-n A_L,\qquad
 S_L^{(1)}=n\sqrt3\,\chi(L) A_L,\qquad
 A_L=\sum_{j+2i=L,\ j\ge s}\tau^i P_i(n,j)a_j,
 \tag{5}
$$

where $\chi(L)=0,1,-1$ for residues $0,1,2$ modulo three, respectively. Indeed $M-s\le M-3$, so (4) applies. When $3\nmid L$, the sine coefficient follows from $(1+\cos(L\alpha))/\sin(L\alpha)=\sqrt3\,\chi(L)$ for odd $L$. For $3\mid L$ it is our free choice.

Multiply the angular derivative of this correction by the next angular error $a_t r^t$ on the first wall and $-a_t r^t$ on the second. In the difference at $M$, the trigonometric factor is

$$
 C_L^{(1)}\sin(L\alpha)-S_L^{(1)}(1+\cos(L\alpha))=-2 S_L^{(1)} .
$$

The derivative also supplies $n+L$. Using (2) for the second multiplication and dividing by $-2\sqrt3\,n\tau^h a_s^2$ gives

$$
 0=Q(n)=\sum_{l,m\ge0,\ l+m\le h} v_l v_m
 \sum_{i=0}^{h-l-m}
 \chi(j+2i)(n+j+2i)P_i(n,j)P_{h-l-m-i}(n+j+2i,t),
 \tag{6}
$$

where $j=s+2l$, $t=s+2m$, $v_l=a_{s+2l}/(\tau^l a_s)$. Here $a_s\ne0$ by (4). Write $x=v_1$, $y=v_2$ and $v_0=1$.

## 4. Why four distinct orders are impossible

Set $X=n(n+M)$, $z_i=i(M-i)$, $D_i=X+z_i$. Each of the four orders gives a distinct positive $X$. We give the simplifications of (6) explicitly. They can be checked by multiplying by the displayed common denominators.

**For $h=1$** the equation is $2x+2s(s+1)/D_1=0$. This holds for at most one positive $X$.

**For $h=2$** the equation is

$$
 0=-4y
 -\frac{2(s+2)((s+2)X+s^3+6s^2+10s+6)}{D_1D_{s+1}}x
 -\frac{s(s+1)(2(s+1)X+2s^3+11s^2+13s+6)}{D_1D_2D_{s+1}}.
$$

The numerator has degree at most three, so four roots force an identity. At $X=-z_2$ only the last term contributes to the cleared numerator, and its parenthesis is $(s-1)(s+2)(2s+1)\ne0$.

**For $h=3$** put $A=s/((s+3)(2s+3))$, $B=s/(3(s+3))$. Collecting the fractions gives

$$
\begin{aligned}
 Q(n)&=2xy+\sum_{i\in I}\frac{c_i}{D_i},\qquad I=\{1,2,s+1,s+2\},\\
 c_1&=\frac{s(s^3+5s^2+5s-1)}{(s+3)(s+4)(2s+3)}
   +\frac{s^3+7s^2+10s-4}{s+4}x
   -2(s+1)(s+2)y+2(s+2)(s+3)x^2,\\
 c_2&=-(s+1)(s+2)(x+A),\\
 c_{s+1}&=\frac{s(s+1)}{3(s+3)(s+4)}+\frac{2(s+2)}{s+4}x+4y,\\
 c_{s+2}&=2(x+B).
\end{aligned}
\tag{7}
$$

For example, the two terms containing $v_3$ vanish since $\chi(s)=\chi(s+6)=0$. The terms containing $xy$ add to $2xy$. The four fractions follow by grouping the coefficients of $1,x,y,x^2$ in (6). The [checker](check_flat_sixty.py) verifies each group separately.

The four $z_i$ increase strictly in the stated order. Since $0<A<B$, $c_2$ and $c_{s+2}$ cannot both be zero. Thus the numerator $N(X)=Q(n)\prod_{i\in I}D_i$ is nonzero. Four positive roots $X_j$ would imply $xy\ne0$ and

$$
 N(X)=2xy\prod_{j=1}^4(X-X_j).
$$

At $X=-z_i$, this has sign $\operatorname{sign}(xy)$, while its value from (7) is $c_i\prod_{l\in I,\ l\ne i}(z_l-z_i)$. Hence $c_2$ and $c_{s+2}$ have the same sign, opposite to $xy$. By (7) this is possible only if they are both positive and $-B<x<-A$. It follows that $y>0$ and $c_{s+1}<0$.

But $|N(-z_2)|<|N(-z_{s+2})|$ since all four roots are positive. Substituting the products and cancelling a common factor gives

$$
 \frac{c_2}{c_{s+2}}<
 \frac{(z_{s+2}-z_1)(z_{s+2}-z_{s+1})}
 {(z_2-z_1)(z_{s+1}-z_2)}
 =\frac{3(s+1)}{(s-1)(2s+3)} .
$$

Solving for $x$ gives $x>-s(s+1)/((s+3)(2s^2+5s-1))$. Consequently

$$
 c_{s+1}>
 \frac{s(s+1)(2s^2-s-13)}{3(s+3)(s+4)(2s^2+5s-1)}>0
$$

for $s\ge3$, contradicting the required sign. This finishes case 2.

## 5. What the local conclusion gives

If one tangent supports its obstacle, one half of the other straight line lies entirely in the open exterior of the supported obstacle, except for the crossing itself. Its total field vanishes on a starting segment of that ray and by analyticity along the whole ray. This contradicts the modulus-one incident wave and the decay of the scattered wave. If one marked boundary component is analytic everywhere, its line equation continues along the entire component, impossible for a closed regular curve.

**What worked.** Successive odd trace equations pair the angular coefficients. At the first useful even order those same coefficients enter quadratically. In the last case counting roots alone falls one short. Comparing the numerator at two negative arguments uses positivity of all four roots and supplies the contradiction.

**Where this stops.** Straight local lines really do admit arbitrarily many independent solutions of (1), with angular parts $\sin(3j\theta)$ for positive integers $j$. Another part of an obstacle can obstruct a ray. Without local symmetry or a straight wall, additional coefficients enter (6). The argument does not address strictly nested obstacles.
