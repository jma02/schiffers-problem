# Two prescribed planar directions and continuation of a common zero arc

Consider a bounded planar sound-soft obstacle with connected exterior $E$
and finitely many $C^2$ boundary components. Suppose that two prescribed
incident fields of frequency $k>0$ have total fields vanishing on one
real analytic arc in $E$. Continue all four real quadratures along the
complexification of this arc. Use the covering disk and the independent
coordinates $z=x_1+i x_2,\ w=x_1-i x_2$ of the
[Green height construction](../scratchpad2/green-heights-and-arbitrary-planar-walls.md).
The poles $a_j$ are material points, one per component. The holomorphic
logarithms
$$
 u_j=\log((z-a_j)/\rho_j),\qquad v_j=\log((w-\bar a_j)/\rho_j)
$$
have positive real part for small enough $\rho_j>0$. Choose their initial
values to be conjugates on the real arc. Put
$$
 L=2+\sum_j(|u_j|+|v_j|),\qquad X=\max(|z|,|w|).
$$

**Result.** For nonparallel directions, both characteristic projections
belong to every Hardy space on the covering disk. More precisely, with
normalized circular means and constants depending on the obstacle, waves
and initial lift, for $p\ge2$,
$$
 \sup_{0<t<1}\|X(te^{i\theta})\|_{L^p(d\theta/2\pi)}
       \le C\log(2+p).                                               \tag{1}
$$
Consequently an isolated pole or an escape of any positive power of
$1/(1-|\zeta|)$ on this disk is impossible. Even pointwise
$X(\zeta)\le C\log(2+\log(1/(1-|\zeta|)))$.

There is also an estimate valid for **one** incident direction. At every
point of a one-dimensional joint-zero germ with comparable large
coordinates, i.e. $C_0^{-1}\le|z/w|\le C_0$, one has
$$
                 |\Im\sqrt{zw}|\le C(C_0),\qquad
                 \sqrt X\le C(C_0)L.                                \tag{2}
$$
No limit on the integer winding numbers is imposed. This estimate
strengthens the sector exclusion in the
[earlier Hankel product argument](../scratchpad2/no-singular-characteristic-mass.md).

The [all-dimensional confinement argument](../scratchpad2/all-dimensional-complex-confinement.md) gives a stronger exclusion in the comparable region using one wave. The proof below records the direct planar argument needed for the moment estimates.

## 1. All winding numbers in the comparable region

We give the details of (2). Rotate so the first incident direction is
horizontal. For a hypothetical sequence with
$|\Im\sqrt{zw}|\to\infty$, choose $r^2=zw,\ z=r\eta,\ w=r/\eta$
with $\Im r>0$. Reflection
$(z,w)\mapsto(\bar w,\bar z)$ preserves the joint-zero equations with
the conjugate determinations and permits $\Re r\ge0$. Pass to a
subsequence with $\eta\to\eta_*\in\mathbb C^*$.
Use the exact decomposition in §1 of the earlier argument,
$$
 W=\frac{N}{\sqrt r}(e^{-ikr} A+e^{ikr}B),\qquad
 \widetilde W=\frac{N}{\sqrt r}(e^{-ikr} C+e^{ikr}D),
$$
where $W,\widetilde W$ are the two continued scattered waves and
$N=1+\max_j |m_j|$ for the active components, with $m_j$ defined by
$$
 \log(z-y)+\log(w-\bar y)
 =2\log r+2\pi i m_j+\log(1-y/z)+\log(1-\bar y/w)
$$
on component $j$. The last two logarithms are small. The coefficients
are holomorphic and uniformly bounded on compact angular annuli for large
$|r|$ in $-\pi/4<\arg r<3\pi/4$, by the Hankel expansions. Their
errors against the leading angular coefficients are uniformly $O(1/|r|)$
because the integer multipliers have been divided by $N$.

If every active $m_j=0$, then $A=0$, and if every active $m_j=-1$,
then $C=0$. Either case gives $W\widetilde W=O(1/|r|)$, impossible.
Otherwise extract limits of the normalized integer vectors as in the
earlier argument. Both limit functions $A_*,C_*$ are nonzero as
holomorphic functions, by independence of the active layer far fields
and their conjugates. Set $G=A_*C_*$. At points of the germ,
$$
 (A+e^{2ikr}B)(C+e^{2ikr}D)=q,\qquad
 q=\frac{r e^{2ikr}}{N^2},\qquad
 e^{ik r(\eta+\eta^{-1})/2}=-W,\quad
 e^{-ik r(\eta+\eta^{-1})/2}=-\widetilde W .                          \tag{3}
$$
At the chosen points $q$ is bounded. Write $r_l,\eta_l,N_l$ for
the sequence and pass to $q_l\to q_*$.

**The transition region $q_*\ne0$.** Here
$\Im r_l=O(\log|r_l|)$ since $N_l\ge1$, so
$r_l/|r_l|\to1$. On every fixed small translated disk $r=r_l+s$
both scattered fields are uniformly bounded for $\eta$ near $\eta_*$
because $N_l e^{k\Im r_l}/\sqrt{|r_l|}=|q_l|^{-1/2}$.
The product equation converges locally uniformly to
$$
                   G(\eta)-q_*e^{2iks}=0.
$$
Its $s$-derivative is nonzero at $(0,\eta_*)$. Thus for all large
$l$ the product equation has a unique nearby graph $s=s_l(\eta)$
on a common angular disk containing $\eta_l$, by Rouché's theorem
on a small $s$-circle. The joint germ lies on this graph. The other
two equations of (3) hold throughout the graph by the identity theorem.
Boundedness of both incident moduli, followed by division of their
logarithms by $|r_l|$, gives $\Im(\eta+\eta^{-1})=0$ on the whole
disk, impossible.

**The region $q_*=0$.** The point $\eta_*$ is a zero of $G$.
Choose a small closed angular disk about it with no zeros of $G$
on the circumference, where $|G|\ge b>0$. The key is to continue
far beyond the starting radius while **holding the integer vector
fixed for each $l$**. Write $R_l=|r_l|$, choose $0<c<b/4$, and use
$$
 {\cal V}_l=\{\,|r|>R_l/2,\quad 0<\arg r<3\pi/4,\quad
      \Im r>\tfrac12\Im r_l,\quad |r|e^{-2k\Im r}<cN_l^2\,\}.
$$
This open set contains $r_l$ for large $l$. Each point connects
along a circle of fixed radius to the positive imaginary axis by
increasing the imaginary part. On that axis the inequalities give
a connected tail since $t e^{-2kt}$ decreases for large $t$.
Thus ${\cal V}_l$ is connected. The small-log formulas give a single
determination there times the angular disk, agreeing locally with the
initial one. The left side of the product equation tends to $G$
uniformly on this set times the angular disk. Rouché's theorem on the
angular circumference gives positive finite degree there.

Take the product of the first incident residual in (3) over the angular
roots, counted with multiplicity. The product is holomorphic in $r$
by symmetric functions, including at branch points. It vanishes on an
open subset by the starting joint germ and finite projection. Thus it
vanishes on all of ${\cal V}_l$. Locally a nonvertical one-dimensional
joint germ therefore lies over every radial value, since the zero set is
analytic with finite fibers and a discrete set cannot project onto an
open disk. Equivalently take a finite local factorization of the product
equation and use the identity theorem on each normalized branch.

For each $l$ choose $T_l$ arbitrarily large relative to $N_l^2$
and $R_l$, and put
$$
 y_l=(2k)^{-1}\log(2T_l/(cN_l^2)).
$$
We can require $y_l>\Im r_l+1$. Then $T_l+i y_l\in{\cal V}_l$,
and $|q|\to c/2$ there. Taking a joint germ at these new values and
passing to a subsequence gives exactly the impossible transition case.
This proves the first bound in (2).

Finally take either sign of $\sqrt{zw}$ near the positive real axis.
The two Hankel expansions now bound both scattered moduli by
$CN/\sqrt X$. Their product is one. Hence $\sqrt X\le CN$.
Comparing the logarithms centered at wall points with those centered at
$a_j$, as in the Green height argument, gives $N\le CL$. This
proves (2).

## 2. Two nonparallel incident directions

Apply the logarithmic layer estimate (2) of the
[Green height argument](../scratchpad2/green-heights-and-arbitrary-planar-walls.md)
to each direction $\delta_j=d_{j,1}+i d_{j,2}$. The two quantities
$\Im(\bar\delta_j z+\delta_j w)=\Im(\bar\delta_j(z-\bar w))$
determine $z-\bar w$ by an invertible real matrix. Thus
$$
 |z-\bar w|\le C\big(\sqrt{(1+|z|)(1+|w|)}+\log L\big).               \tag{4}
$$
For sufficiently unequal coordinates the square root term is at most
$X/4$ after multiplication by $C$, while the left side is at
least $X/2$, once $X$ is large. Consequently $X\le C'\log L$
in that region. On the remaining region (2) gives $X\le C'L^2$.
This yields the global bound $X\le C'L^2$. In particular no path of
common zeros on which the lifted logarithms have bounded imaginary
parts can escape to infinity, as then $L=O(\log(2+X))$.

For $0<a<1$ the functions $u_j,v_j$ have bounded $a$-th power
means. For instance $\Re(u_j^a)\ge\cos(\pi a/2)|u_j|^a$ is harmonic.
It follows that $z,w$ have bounded $p$-th power means for every
$0<p<1/2$. By the boundary-limit argument of §2 of the Green height
note, almost every radius ends at a finite pair with at least one
coordinate on the physical wall or its conjugate. At those endpoints
(4) reduces to
$$
                         X_b\le C(1+\log L_b).                       \tag{5}
$$
Here $L_b$ contains only finitely many absolute values of logarithms
with finite radial limits almost everywhere. In particular the
$a$-moment of $L_b$ is finite, so (5) gives an exponential moment
of $X_b$. The estimates on the disk transfer by
$$
 |z|^q\le {\cal P}(|z_b|^q),\qquad |w|^q\le{\cal P}(|w_b|^q),
                  \qquad 0<q<1/2 ,
$$
where ${\cal P}$ is Poisson extension. Indeed the submean inequality
on smaller circles passes to the limit by uniform integrability, using
the power bound at any exponent strictly between $q$ and $1/2$.
Jensen then gives $|z|^p,|w|^p\le{\cal P}(X_b^p)$ for $p\ge q$.

For clarity we give an elementary moment estimate for the logarithms.
The real part of each $u_j$ is bounded by $C+\log(1+X)$ and
similarly for $v_j$. The exponential moment just proved and the
Poisson bound imply that their real parts have $L^p$ circular means
at most $Cp$ for $p\ge2$. For any holomorphic $u$ on the disk
and even $p$, write $U=\|u\|_p,\ V=\|\Re u\|_p$ on a circle.
Since $\bar u=2\Re u-u$, expansion of
$u^{p/2}(2\Re u-u)^{p/2}$, the mean identity for $u^p$ and
Hölder give
$$
 U^p\le |u(0)|^p+U^p\big((1+2V/U)^{p/2}-1\big).
$$
If $U\ge 4pV$ the last parenthesis is below $1/2$, so
$U\le 2|u(0)|$. Otherwise $U<4pV$. Passing to the next even
integer gives $\|L_b\|_p\le Cp^2$ by Fatou. Since
$\log L_b\le 2\log p+L_b/p^2$, (5) now proves (1).
Finally the Poisson kernel is at most $2/(1-|\zeta|)$. In the bound
for the $p$-th powers choose $p=2+\log(1/(1-|\zeta|))$, obtaining
the claimed pointwise estimate.

**What worked.** The radial continuation removes all winding restrictions
from the comparable-coordinate estimate. Two independent incident
directions then remove the exceptional orientation in the very unequal
region. In particular, simple poles and unbalanced unbounded ends on
fixed determinations are excluded without a choice of escape ray.

**What remains.** Neither estimate excludes a bounded common-zero curve
in the product exterior that ends with one coordinate on an analytic wall
and the other free. The finite boundary data in (5) can be nonzero.
The logarithm of a logarithm bound does not imply boundedness, let alone
removability on a boundary arc. For antipodal directions the matrix in
(4) has rank one. The proof of (2) still holds in that case.
