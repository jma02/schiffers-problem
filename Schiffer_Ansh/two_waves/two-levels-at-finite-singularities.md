# Two exterior levels and singularities at nonzero parameter values

Let $F$ be holomorphic, regular and injective on a neighborhood of
the closed unit exterior, with a simple pole at infinity. For $R>1$
let $K,W$ be the planar Jordan domains enclosed respectively by
$F(\{|s|=1\})$ and $F(\{|s|=R\})$. Here we compare $K$ and $W$
themselves, with no additional obstacles. There is no convexity
assumption. The incident wave is $e^{ik d\cdot x}$ with any
$k>0$ and $d\in S^1$.

**Theorem.** Either of the following conditions on $F$ implies
$u_K^\infty(\cdot,d)\ne u_W^\infty(\cdot,d)$.

1. From the inner side of the unit circle $F$ continues along a path
   in $0<|s|<1$ to an isolated essential singularity at some $s_*\ne0$
   in that disk. A finite branched parameter is allowed. More precisely,
   on arrival there is a continuation holomorphic on a full punctured
   disk in $\tau$ with $s=s_*+\tau^m$, $m\ge1$, essential at $\tau=0$.
2. For some $0<\rho<1$, $F$ is holomorphic on $|s|>\rho$ and there
   are **no** finite constants $C,p_0>0$ such that
   $$
       \max_{|s|=r}|F(s)|\le C(r-\rho)^{-p_0}
                 \quad\text{for all }r\text{ close to }\rho
                 \text{ from above}.
   $$
   No continuation through any part of that circle is required.

For example the first condition allows an off-center term
$\epsilon\exp(1/(s-s_*))$ with $0<|s_*|<1$ added to $s$, for
sufficiently small nonzero $\epsilon$. For an example of the second
take $F(s)=s+\epsilon\sum_{n\ge1} e^{\sqrt{2^n}}(\rho/s)^{2^n}$.
The series converges on the indicated exterior, and at
$r=\rho\exp(2^{-n})$ its $n$-th term without $\epsilon$ is
$e^{\sqrt{2^n}-1}$. Both examples are regular and injective on a
slightly larger exterior by smallness. For instance the Lipschitz
constant of $s^{-j}$ on $|s|\ge r_0>0$ is at most $j r_0^{-j-1}$
by factoring a difference.

**Corollary.** The same uniqueness conclusion holds if $F$ is
single-valued and holomorphic in the punctured plane except for a
closed discrete set of isolated singularities there. If there is a
nonzero singularity, continue to one along a path avoiding the others.
A pole is handled by the
[two-pole argument](../scratchpad2/two-pole-track-rigidity.md)
and an essential singularity by part 1. Removable singularities can
be filled. If there are none left in $\mathbb C^*$, apply the
[theorem for a meromorphic end](two-zeros-at-an-essential-end.md).
In particular accumulation at zero is allowed. All assertions imply
separation for either wave of a prescribed pair.

The main point of the proof is how to use the two zeros even when
the straight line segment between their complex coordinates crosses
the obstacle. We integrate on an arc in the actual exterior and
recover the field from the two sides of a Cauchy integral on the arc.

## 1. Two continuations with a common parameter

Suppose there is equality. Write $X=x_1+i x_2$, $Y=x_1-i x_2$ for
the two independent complex coordinates and $p=k^2/4$. Let
$Y(v)=F^\#(v)=\overline{F(\bar v)}$. We work in the exterior of
$K$ in $X$, on the cover $X=F(e^z)$ with $\Re z>0$. Denote by
$U(X,v)$ the continued total field evaluated at $X,Y(v)$.
Rellich's lemma gives zero on both walls. As in
[Section 2 of the two-pole argument](../scratchpad2/two-pole-track-rigidity.md),
on continuation in $0<|v|<1$ we have

$$
 U_{Xv}=-pY'(v)U,\qquad U(q_1(v),v)=U(q_2(v),v)=0,\qquad
 q_1(v)=F(1/v),\quad q_2(v)=F(R^2/v).
 \tag{1}
$$

The lifts of the two points are $-\log v$ and $2\log R-\log v$.
We recall why one branch suffices. Initially the Green formula over
$\partial K$ gives the field on the product of the two covered
exteriors. The outer zero identity holds there by analytic continuation
from its real circle. Near the inner rim the homogeneous analytic
boundary condition gives a holomorphic germ in the two independent
coordinates and the first identity of zero trace. At a point of this
rim extend the germ in $v$ across the rim for all compact sets of
exterior $z$ by integrating the mixed equation from the two edges
of a rectangle. One edge is in the original exterior product and
the other is the local germ at a fixed nearby exterior $z$. Ordered
integration in both variables gives a convergent series bounded on
compact paths by a constant times $\sum C^j/(j!)^2$. Both zero
identities therefore hold just inside. Afterwards continue $U_X$
by the linear equation

$$
          (U_X)_v=-pY'(v)\int_{q_1(v)}^X U_X(S,v)\,dS .
 \tag{2}
$$

The primitives on the cover are bounded operators on compact
rectangles in $z$ containing the tracks. Integration in $v$ gives a
unique continuation on every compact path on which $Y$ continues.
Recover $U$ by the same primitive. The second zero persists by
analytic continuation. This procedure does not divide by $Y'$.

Choose an initial exterior $v_0$ so that the change in $U_X(X,v_0)$
around the obstacle is a nonzero entire function of $X$. Indeed it is
$P_X(X,Y(v_0))$ from
[Section 1 of the preceding proof](two-zeros-at-an-essential-end.md).
That calculation applies also to the Green formula on $\partial K$
since all its source points have winding one inside the loop.

## 2. Large values reached along short paths in the parameter

For part 1 use $v=\bar s_*+t^{-m}$ near the given end on its
specified sheet. For part 2 use $v=1/t$ for $1<|t|<1/\rho$.
In both cases write

$$
                 Y(v(t))=g(t)+h(1/t),
$$

splitting the Laurent series into nonnegative and negative powers
on the terminal annulus. Here $h(1/t)$ and its total radial variation
remain bounded near the outer end. In part 1, $g$ is transcendental
entire. In part 2, $g$ is holomorphic for $|t|<1/\rho$ and its
maximum modulus grows faster along a sequence than any fixed power
of the inverse distance to that circle.

We prove the following selection of radii, including the variation
estimate needed in a finite annulus. Put

$$
 l_{\rm end}=\infty\ \text{or}\ \log(1/\rho),\qquad
 M(l)=\max_{|t|=e^l}|g(t)|,\qquad \phi(l)=\log M(l).
$$

There exist $l_j\uparrow l_{\rm end}$, maximum points
$T_j=e^{l_j+i\theta_j}$, $|\theta_j|\le\pi$, and
$m_j\to\infty$ with $M_j=M(l_j)\to\infty$ such that

$$
 \frac{g(T_j e^{w/m_j})}{g(T_j)}\longrightarrow e^w
                   \quad\text{locally uniformly in }w .
 \tag{3}
$$

For $L_j\to\infty$ sufficiently slowly the variation of $Y$ from a
fixed initial radius along the radius of $T_j$ up to
$T_j e^{-L_j/m_j}$ is $o(M_j)$. Part 1 is just
[Section 2 of the preceding proof](two-zeros-at-an-essential-end.md).

For part 2, $\phi$ is convex, tends to infinity, and has unbounded
right derivative. Let $b_n$ be the first point where this derivative
reaches or exceeds $2^n$, for large $n$. Set $a_n=\phi(b_n)$.
We have $\limsup a_n/n=\infty$. Otherwise
$b_{n+1}-b_n\le 2^{-n}(a_{n+1}-a_n)\le C n 2^{-n}$, so
$l_{\rm end}-b_n\le C' n 2^{-n}$. Taking
$n=\lceil 2\log_2(1/(l_{\rm end}-l))\rceil$ gives $l\le b_n$
near the end and $\phi(l)\le a_n=O(\log(1/(l_{\rm end}-l)))$,
contrary to the hypothesis.

For integers $K_0\to\infty$ choose $n+1$ an arbitrarily late
record of $a_i-K_0 i$ among indices from a fixed starting index
$n_0$ onwards. Then

$$
 a_{n+1}-a_i\ge K_0(n+1-i),\qquad n_0\le i\le n .
 \tag{4}
$$

In $[b_n,b_{n+1}]$ take the subinterval where
$K_0/8\le a_{n+1}-\phi(l)\le K_0/4$. Its length is at least
$K_0/(8\cdot2^{n+1})$. Divide it into $\lfloor\sqrt{K_0}\rfloor$
equal pieces. On the interior of one piece the slope varies by at
most $2^n/\lfloor\sqrt{K_0}\rfloor$. At its midpoint $l_j$ take
$m_j=\phi'_+(l_j)$. In units of $1/m_j$ the distances to the ends
of the piece tend to infinity, and
$\phi(l_j+u/m_j)-\phi(l_j)\to u$ uniformly on bounded real intervals.
The holomorphic quotients in (3) are locally bounded and every limit
has value one at zero and modulus bounded by $e^{\Re w}$. This
proves (3) by the maximum principle.

Apply Cauchy's estimate on logarithmic disks of radius $1/m_j$ to
bound the radial variation of $g$ from logarithmic radius $b_{n_0}$
by

$$
 m_j\int_{b_{n_0}}^{l_j-L_j/m_j} M(l+1/m_j)\,dl .
$$

After the shift, each block $[b_i,b_{i+1}]$ for $n_0\le i<n$
contributes at most $2^{n+1-i}e^{a_{i+1}}$ including the prefactor,
by the lower slope $2^i$. Their sum divided by $M_j$ is at most

$$
             \sum_{h=1}^\infty 2^{h+1}\exp(-K_0 h+K_0/4)=o(1)
$$

by (4). The last block contributes at most
$2M_j\exp(-(L_j-1)/2)$ by the lower slope $2^n$.
This proves the variation estimate.

## 3. A decomposition on a curved arc

Pass to a subsequence so that $v(T_j)$ tends, on the indicated
logarithmic cover, to $v_*$ with $0<|v_*|<1$. For part 1 this
uses the bounded local logarithm near $\bar s_*$ and for part 2
the bounded angles. The two limiting points in (1) are distinct
by exterior injectivity. Normalize by

$$
 a=q_1(v_*),\quad D=q_2(v_*)-a,\quad x=(X-a)/D,\quad
 y=\frac{D}{|D|}\frac{Y(v)-Y(v_0)}{M_j},\quad
 N=\sqrt{p|D|M_j}.
$$

Write $V(x,v)=U(a+Dx,v)$ and $f(x)=V_x(x,v_0)$. In particular
$f$ is **independent of $j$**. Let $\gamma$ be the image in the
$x$-plane of the exterior radial arc
$X=F(r/v_*)$, $1\le r\le R^2$, on the designated lift.
It is a fixed simple analytic arc from 0 to 1, and $f$ is
holomorphic on a neighborhood of this arc.

Fix any sufficiently large bounded interval of lifted arguments
of $\zeta$ about zero. We claim that on
$0<|\zeta|<2$ with these arguments,

$$
 I(N\zeta):=\int_\gamma e^{-N\zeta x} f(x)\,dx
      =A_j(\zeta)-e^{-N\zeta}B_j(\zeta)+E_j(\zeta),
 \qquad |A_j|+|B_j|\le e^{o(N)},\quad |E_j|\le e^{-H N}.
 \tag{5}
$$

Here $H>0$ can be prescribed arbitrarily before the construction.
The coefficients are holomorphic on the lifted regions, with
estimates on each compact portion for all sufficiently large $j$.

We detail the changes to the
[finite integral calculation, Sections 2–3](two-zeros-at-an-essential-end.md).
Start at $v_0$ and continue to the fixed starting radius in Section 2,
rotating there to the selected initial point by bounded angles.
Take the specified continuation path in part 1. This first part
stays on compact lifted charts with uniformly bounded fields on
compact exterior $X$-sets. Continue radially as in Section 2. On
these portions $\mathrm{var}(y)=o(1)$ and the lengths of the two
moving points on the radial portion stay bounded. In fact $v=1/t$
or $\bar s_*+t^{-m}$ has bounded radial variation there, and the
two functions $q_i$ are regular on the compact range of $v$.

Finally go in the inverse from (3) to $y=-B\zeta$ with $B$ a large
fixed positive number. Indeed, on $|w|\le3L_j$, with $L_j$ growing
sufficiently slowly, $y$ at $t=T_j e^{w/m_j}$ is a unit constant
times $\exp(w+o(1))$ with logarithmic derivative $1+o(1)$. This
follows by (3) and a diagonal choice including the bounded Laurent
remainder and the constant subtraction. The logarithm after removal
of the unit factor is injective by segment integration and covers
$|w|\le2L_j$ by Rouché's theorem. Rotate at the initial small
modulus of $y$, then follow the ray of $-B\zeta$. This costs
$O(1+L_j)$ in $w$ and at most $2B+o(1)$ in $y$. Both normalized
moving points have length $o(1)$ on this last part and stay within
$o(1)$ of their limits 0 and 1, since $L_j/m_j\to0$.
Throughout, $\Re(y/\zeta)\le o(1)$.

For clarity, use a fixed compact rectangle on the exterior $z$-cover
containing the radial and final tracks and $\gamma$ in its interior,
with path distance measured in $x$. The equation is
$V_{xv}=-N^2 y'(v)V$. With a moving zero $q$ in normalized coordinates
the supremum norm of $V_x$ weighted by
$\exp(-h_0\operatorname{dist}(x,q))$ increases by at most

$$
       \exp\left(h_0\,\mathrm{length}(q)
                       +N^2\mathrm{var}(y)/h_0\right).
$$

This follows from (2) since the primitive from $q$ has weighted
operator norm at most $1/h_0$ along shortest paths. The bound is
valid also in the local parameter $t$ by the chain rule. Use
$h_0=N\sqrt{\mathrm{var}(y)+1/N}$ on the radial portion to bound
the field and its derivative by $e^{o(N)}$ across the rectangle.
On the final portion take $h_0=N/\sqrt{\delta_j}$ with
$\delta_j\to0$ bounding both lengths there and the distances to the
respective limits. Using the two zeros separately bounds $V$ at
0 and 1 by $e^{o(N)}$. Taking instead $h_0=N\sqrt{1+B}$ bounds
$V_x$ on $\gamma$ by $\exp((C\sqrt{1+B}+o(1))N)$ with $C$
independent of $B\ge1$.

Integrate

$$
 \partial_v(e^{-N\zeta x+Ny/\zeta}V_x)
 =(Ny'/\zeta)\partial_x(e^{-N\zeta x+Ny/\zeta}V)
$$

on $\gamma$ and along the parameter path. The two coefficients are
$(N/\zeta)\int e^{Ny/\zeta}V\,dy$ at $x=0,1$, respectively.
They are holomorphic by integration on the chosen lift in the
terminal inverse chart. The terminal integral on $\gamma$ costs
at most a constant times
$\exp((-B+2\max_\gamma|x|+C\sqrt{1+B}+o(1))N)$.
Choosing $B$ large gives (5).

## 4. Recovering the jump of a Cauchy integral

Set
$$
                 L(w)=\int_\gamma\frac{f(x)}{x-w}\,dx
                    \qquad(w\notin\gamma).
$$

We construct approximations that can be continued along any fixed
finite family of piecewise smooth paths avoiding **only 0 and 1**.
The construction is local along the paths. The approximations have
subexponential size on fixed disks along them and agree on successive
overlaps up to exponentially small errors. The same approximation
returns after any loop with zero winding about each endpoint.

Start at a large negative real $w_0$ with
$\Re(x-w_0)>1$ along $\gamma$. In a small disk there,

$$
         L(w)=\int_0^N e^{\lambda w} I(\lambda)\,d\lambda
                              +O(e^{-N}).
 \tag{6}
$$

This follows by integrating in $\lambda$ first. For each path starting
there follow continuous arguments of $w$ and $w-1$, both starting
at $\pi$. Near a point of the path choose real angles
$\theta_0,\theta_1$ given at its center by
$\theta_s=\pi-\arg(w-s)$, $s=0,1$. Keep the angles fixed on a
small disk where
$\Re((w-s)e^{i\theta_s})<-\eta<0$ for $s=0,1$. At the initial
point both angles are zero. Define on each such disk

$$
 \begin{aligned}
 L_j(w;\theta_0,\theta_1)
    ={}&\int_0^N e^{\lambda w} I(\lambda)\,d\lambda\\
       &+N\int_1^{e^{i\theta_0}} e^{N\zeta w} A_j(\zeta)\,d\zeta
        -N\int_1^{e^{i\theta_1}} e^{N\zeta(w-1)} B_j(\zeta)\,d\zeta .
 \end{aligned}
 \tag{7}
$$

Both extra integrals follow the indicated lifted arcs of the unit
circle. Take in (5) an angular interval large enough for every arc
used, and $H>2+\sup |w|$ on the finite family of disks. These choices
are made once. Refine the disks along each path so on successive
overlaps the short arcs between the respective angles retain strict
decay with a common positive margin. This is possible by continuity
and compactness. Thus successive formulas in (7) differ by at most
$e^{-\eta' N}$ on those overlaps for some $\eta'>0$, by (5).

The key estimate is $|L_j|\le e^{o(N)}$ on these disks. To prove it,
split the first integral in (7) at $\epsilon N$ with $0<\epsilon<1$
fixed. The first part is bounded by
$C N\exp(C'\epsilon N)$ directly from the integral defining $I$.
On the rest put $\lambda=N\zeta$ and use (5). The error is
exponentially small by the choice of $H$. For each coefficient,
the radial integral from $\epsilon$ to 1 followed by the unit arc
can now be moved to an arc at radius $\epsilon$ followed by the
radial segment to $e^{i\theta_s}$. This is Cauchy's theorem on the
logarithmic cover, also for arcs longer than one turn. The small
arcs cost at most $\exp(C''\epsilon N+o(N))$ and the final radial
segments at most $\exp(-\epsilon\eta N+o(N))$. Let $\epsilon$ tend
to zero after taking the upper limit of the logarithm divided by $N$.
This proves the estimate.

It follows that along any chosen path avoiding $\gamma$, (7)
approximates $L$ to exponential accuracy on smaller disks. Start
with (6) and use successive overlaps. On each disk the error is
holomorphic of size $e^{o(N)}$, exponentially small on a smaller
open disk. The maximum principle applied to the logarithm of its
modulus on the disk with that smaller disk removed propagates the
estimate to compact subsets, with a possibly smaller positive
exponent. Only finitely many disks are needed. This reasoning also
continues an approximation along any path where the function being
approximated admits continuation, provided 0 and 1 are avoided.

Take an interior point $w_*$ of $\gamma$. Since a simple smooth arc
does not disconnect the plane, reach both sides of a small disk at
$w_*$ from $w_0$ without crossing $\gamma$. The two restrictions of
$L$ extend through the arc in that disk, and their difference in
one order is $2\pi i f(w)$ by the residue theorem. In detail, one
deforms a short piece of $\gamma$ to opposite sides within a chart
of $f$. The two deformations differ by a small closed contour around
$w$. Continuing the two approximations (7) into the disk therefore
approximates $2\pi i f$ by their difference to exponential accuracy.
The lifts for this difference are now fixed.

Finally take a loop based at $w_*$ that winds once around the
normalized obstacle and zero times about 0 and 1. For example go
in the exterior avoiding these two points to a sufficiently close
outer parallel curve of the obstacle, follow it once positively and
return along the same path. Both points are strictly exterior.
Include this loop after each of the two previous paths when choosing
the finite family in (7). The continued difference still approximates
$2\pi i f$ exponentially well by the same disk argument, now using
the continued physical $f$ in the exterior. At the end, both lifted
angles for each of the two approximations return to their original
values. Choose the same terminal angles as at departure. Thus the
difference in (7) returns **exactly** to its original germ. Sending
$j$ to infinity forces $f$ to return to its original germ as well.

But $f$ changes by $D P_X(a+Dw,Y(v_0))$, a nonzero entire function
by Section 1. It cannot vanish on the final disk. This contradiction
proves the theorem. $\square$

**Outcome and limitations.** The two moving zeros control two
separate integrals in (5). Following their angles independently in
(7) permits the continuation around the obstacle even if the chord
of $\gamma$ enters it. The selection in Section 2 uses no bound on
the number of other singularities on the first singular circle.
Polynomial growth there need not give any continuation across it,
and finite branching with bounded values need not be removable.
Also, arbitrary nested walls need not be two levels of the same
exterior conformal map. These are genuine restrictions of this proof.
