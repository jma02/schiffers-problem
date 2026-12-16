# Every component over a narrow exterior sector has infinitely many sheets

Use the [paired cusp hypotheses](paired-cusps-of-a-common-zero-curve.md) for two prescribed nonparallel directions and a planar rational exterior with simple, distinct nonzero interior poles. Let $P,Q$ be the two projections on the normalization of a reached off-rim common zero curve, with values in the universal disks of the punctured parameter spheres. In a fixed lift at $t=0$ put
$$
                 z=\log X,\qquad X=f(1/t)-f(1).
$$
The simple pole identifies a smaller lifted end with a right half-plane in $z$.

**Theorem.** Fix any $\epsilon>0$ and sufficiently large $H_0$. Above the region
$$
                  D=\{\,\Re z>H_0,\quad |\Im z|<\epsilon\Re z\,\},
$$
take any connected component $V$ of $P^{-1}(D)$. For every $z$ in $D$ outside a set of logarithmic capacity zero, the fiber in $V$ contains infinitely many distinct $Q$ values. The result also holds at $u=\infty$ with the projections exchanged.

Thus even a component allowed infinitely many branch points cannot have finite degree over this narrow region. The [sector result for a single inverse](no-inverse-over-an-exterior-sector.md) did not address permutations between branches. The [horodisk theorem](infinite-fibers-over-every-exterior-horodisk.md) used the full half-plane to obtain linear growth rates. In a sector the opposite logarithm may have much larger growth.

## 1. The alternative of a finite projection

If the conclusion fails, $P:V\to D$ is proper of some finite degree. Here are the details of the reduction. On a universal disk of $V$, both original disk projections have interior radial limits almost everywhere by the bounded distance means in Section 2 of the paired cusp proof, since one projection stays in one lifted horodisk. Properness of the pair with finite fibers implies the corresponding paths converge in the normalization. The limit must project to the boundary of $D$, since an interior limit there would give a limit in $V$ and hence inside its covering disk. After conformally identifying $D$ with a disk the first projection is therefore inner. In Section 1 of the [global fiber proof](infinite-fibers-on-the-normalized-curve.md) apply the Jensen comparison with this first disk and the unchanged second disk. If $P$ stays in a compact subset of $D$ while a sequence leaves compact subsets of $V$, $|Q|\to1$ by properness of the pair. Thus the same finite-fiber argument applies. The exceptional sets still have capacity zero in $D$ since conformal changes of coordinates preserve finite logarithmic energy on compact subsets, by local comparison of distances.

On narrower terminal sectors write $H=\Re z$. The estimate $1-|Q|\ge c H^{-M}$ for some finite $M$ follows by the finite product inequality (1) of the horodisk proof on a translated sector inside $D$, mapped to a half-plane by a power. One may take a component over that sector, since each maps properly onto it. There are at most the original degree many such components. The estimates in Section 1 of the single-inverse proof are pointwise once this bound is known. They place each component in a fixed second lift. Put $Y=\overline{f(\bar u)-f(1)}$. The alternatives there, uniformly over the sheets, give
$$
\begin{array}{lll}
 v=\log Y,& \Re v\ge H-C, & u\to\infty\ \text{or}\ u\to r_j=\bar p_j,\\
 v=-\log(Y-y_0),&\Re v\ge 2H-C,&
               u\to s_j=1/p_j,\quad y_0=\overline{f(1/\bar p_j)-f(1)} .
\end{array}                                                               \tag{1}
$$
We have $|v|\le C H^M$ throughout, and $\Re v\le H+C$ in the case $u\to\infty$. Increase $M$ as needed. Fix one component over a late sector and write $m$ for its degree. We can restrict the whole finite projection to smaller sectors, counting all its sheets there even if it disconnects.

The $m$ values of $v$ are the roots of a monic polynomial in the value variable with holomorphic coefficients of polynomial growth in $H$. Its discriminant is not identically zero. Indeed $(z,v)$ determines the point of the product on the specified lifts and the normalization is one-to-one over smooth points. As in Section 1 of the horodisk proof, there are at most $C H^{M_0}$ discriminant zeros in the block $H/2<\Re z<2H$ of a narrower sector for some fixed $M_0$. Divide the discriminant by a large power of $z$ and apply Jensen after a power map on an interior translated sector and a disk map. The same count holds after adding an affine function of $z$ to all the roots.

## 2. Locating a group with a large derivative

We use $g=v$ in the second line of (1) and $g=v-z+C_0$ in the first, taking $C_0$ so that $\Re g\ge1$. Write
$$
             S(z)=\sum_{P=z}g,\qquad A(H)=\Re S(H).
$$
Here and below the fiber is that of the finite projection just chosen. Harnack's inequality gives $1\le\Re g\le C A(H)$ on a disk of radius $c H$ about $H$. The derivatives of $S$ of orders one and two are bounded there, on decreasing $c$, by $C A(H)/H$ and $C A(H)/H^2$, by applying the disk estimate for a positive-real-part function.

Consider either of the following cases.

* For $g=v$ we can choose $H\to\infty$ with $A'(H)\ge 7m/4$ and $A'(H)\ge c A(H)/H$. Indeed if $A(H)/H$ is bounded, use $A(H)\ge 2mH-O(1)$ and the mean value theorem. Otherwise take first passages of $A(H)/H$ to increasing record levels.
* For $g=v-z+C_0$ suppose $A(H)$ is unbounded. Take first passages of $A(H)\exp(1/\log H)$ to increasing record levels. We obtain $A(H)\to\infty$ and $A'(H)\ge A(H)/(H\log^2 H)$.

In either case, on a real interval centered at $H$ of length $c_1 H/\log^2 H$ the lower derivative bound persists up to a fixed factor by the second derivative estimate. In the first case we can keep $A'\ge 5m/3$.

We now prove the following local assertion. For every fixed sufficiently large $B$, on a disk of radius $100$ about some real point $a$ in this interval there is a nonempty group of the actual sheets, forming a finite proper projection there, and a holomorphic function $p$ such that
$$
                    |g-p|\le H^{-B}\quad\text{on the group}.                \tag{2}
$$
Writing $D_1=p'(a)$, we have, uniformly on that disk,
$$
\begin{aligned}
       p'(z)&=D_1+o(|D_1|),\\
       \Re D_1&\ge 3/2  && (g=v),\\
       \Re D_1&\ge c_2 A(H)/(H\log^2 H) && (g=v-z+C_0).                    \tag{3}
\end{aligned}
$$
In fact we can keep $\Re D_1\ge 8/5$ in the first case. The location may depend on $B$. The size $100$ can be replaced by any fixed constant.

To prove this, approximate the coefficients of the monic equation for $g$ by their Taylor polynomials at $H$ of degree at most $C_B\log H$. On a disk of radius $c H/2$ we can achieve error $H^{-J}$ for an arbitrarily large fixed $J$ by the geometric remainder estimate. An arbitrarily small constant perturbation of the constant coefficient makes the approximating discriminant nonzero at the center, since the polynomial there has finitely many critical values. Keep the same error bound by approximating more accurately first. Throughout the disk each root of either equation is within $H^{-B-10}$ of some root of the other, for sufficiently large $J$. Indeed both sets of roots have polynomial bounds by the coefficient bounds. Substituting any one in the other monic equation gives a product of $m$ differences of modulus at most a fixed polynomial times $H^{-J}$.

The approximating discriminant is a polynomial of degree $O_B(\log H)$. Choose $a$ in the indicated interval avoiding its zeros by at least $R_0=c_B H/\log^3 H$, possible by deleting intervals of total length at most $O_B(R_0\log H)$ with $c_B$ small. All approximating roots are then holomorphic on the disk of radius $R_0$. Their sum differs from $S$ by $O(H^{-J})$ with derivative error $O(H^{-J}/H)$ at $a$, by the first coefficient. Choose a root $p$ with largest real derivative there. The lower bounds of (3) follow by averaging. Each approximating root has real part between $1/2$ and $C A(H)$ by the root comparison. The second derivative of $p$ on the half disk is therefore bounded by $C A(H)/R_0^2$. This is $o(|D_1|)$, proving the variation estimate.

For separation, every difference $d$ between $p$ and a different approximating root is zero-free on the disk of radius $R_0$ and bounded by $H^{M_1}$ for a fixed $M_1$. Apply Harnack to $\log(H^{M_1+1}/|d|)$. Its ratio to its central value is $1+O(1/R_0)$ on the fixed disk of radius $100$. Choose $l\in[B+1,B+6]$ with distance from each number $-\log|d(a)|/\log H$ at least $1/(2m)$, which is possible since there are at most $m-1$ such numbers. Every difference remains either smaller than $H^{-l}/2$ or larger than $2H^{-l}$ on the fixed disk. This follows directly from the two-sided Harnack estimate, even when the central logarithm is very large. Thus no actual root can meet $|g-p|=H^{-l}$ by the root comparison, and there is at least one inside at every point. The inside group is open and closed over the disk and inherits properness, proving (2).

## 3. A group at a finite second coordinate

Suppose $g=v=-\log(Y-y_0)$. We need the following estimates on the actual sheets in every fixed strip $|\Im z|\le C_*$. Write $T=|X|$. Use normalized signed fields with incident planes $e^{\alpha X+\beta Y}$, $\alpha\beta=-k^2/4=-\lambda$ as in the [rational arc proof](rational-exteriors-and-algebraic-arcs.md). For the vertical trace $L$ and each fixed $\delta>0$,
$$
\begin{aligned}
   |L(Y)|&\le C_\delta e^{\max(0,\Re(\alpha X))+\delta T},\\
    L(Y)&=-e^{\alpha X+\beta y_0}(1+o(1)),\qquad
    U_X(X,Y)=e^{\alpha X+\beta Y}(\alpha+o(1))
                    &&(\Re(\alpha X)\ge cT).                             \tag{4}
\end{aligned}
$$
The partial derivative holds at fixed $Y$. We check that branching does not affect these estimates.

Lift a horizontal segment backwards from the given point to a fixed late cutoff in $\Re z$, continuing through branch values by local power coordinates. Over a unit interval near $\Re z=j$, the length in $Y$ is $O(j^{M_2}e^{-2j})$ for some fixed $M_2$. In fact $|Y-y_0|\le C e^{-2j}$ on neighboring disks by (1). At a point of distance $d$ from discriminant zeros, capped at a small fixed radius, the derivative on a regular sheet is at most $C e^{-2j} d^{1/m-1}$. To see this, scale $Y-y_0$ by $e^{2j}$ and use the bounded symmetric polynomial coefficients on a fixed disk. A displaced root at distance $r$ in the base makes the central monic polynomial $O(r)$ by Cauchy, so it lies within $C r^{1/m}$ of the central multiset. A connected lift stays within a union of at most $m$ intersecting such disks. Apply Cauchy's derivative estimate on the regular disk of radius $d/2$. Integration of the resulting bound, summing the integrable powers for the polynomially many nearby zeros, gives the asserted length estimate.

Use the integrated characteristic formula as in Section 2 of the horodisk proof. With $l=L-e^{\beta Y}$, the source at each partial endpoint of radius $t$ is the negative plane plus a term bounded by $C e^{C\sqrt t}$ from the horizontal scattered trace and fixed initial histories. These histories are uniformly bounded at the cutoff by properness over the compact starting segment. The remaining vertical kernel against $l(w)\,dw$ is, up to sign, $X J'(X(Y-w))$, where $J(a)=\sum_{n\ge0}(-\lambda a)^n/(n!)^2$. Use weights $e^{\rho t}$ with $\rho=\max(0,\Re(\alpha X)/t)+\delta$ along the ray, or $\rho=\Re(\alpha X)/t$ on the growing rays of (4). On the earlier part with old radius at most $t/2$ the weighted kernel is bounded by $Ct e^{C\sqrt t-\rho t/2}$ and the length is bounded. On the rest the kernel is $O(t)$ and the length is $O(t^{-2}(\log t)^{M_2})$. Thus the weighted norm tends uniformly to zero. Starting sufficiently late, the supremum inequality bounds the trace by the weight times a constant. Substitution gives the relative estimate for $L$. For $U_X$ the differentiated kernel is $-\lambda J(X(Y-w))$ up to sign and obeys the same bounds. The fixed histories still cost $O(e^{C\sqrt t})$ after differentiation by Cauchy's estimate. This gives (4).

At every point some signed field has $\Re(\alpha X)\ge cT$ by nonparallelism. The last estimate in (4) shows that projection to $v$ has no ramification on these strips sufficiently far out.

Take the group in (2)–(3). Choose a point $z_0=a+i\phi$, $|\phi|\le\pi$, and a point on that group over it with value $v_0$. On the disk $|z-z_0|\le 30$ all the grouped values satisfy
$$
       v-v_0=D_1(z-z_0)+o(|D_1|)|z-z_0|+O(H^{-B}).
$$
Projection of the group in this disk over $|v-v_0|<20$ is proper since the circumference is avoided. It is unramified by (4). Thus the chosen point gives a single holomorphic inverse over the $v$ disk. For $|v-v_0|\le 10$ we have
$$
           z(v)=z_0+O(1/|D_1|),\qquad z'(v)=(1+o(1))/D_1.                  \tag{5}
$$
Indeed the first bound holds up to radius $19$, and (2) then gives $D_1(z(v)-z_0)-(v-v_0)=o(1)$ there. Apply Cauchy's formula.

This is precisely the turn needed in Section 2 of the single-inverse proof. In its notation $q_H=1/D_1$ has modulus at most $2/3$, bounded below by a fixed inverse power of $H$ by the polynomial bounds and Cauchy, and $\Re q_H\ge(3/2)|q_H|^2$. Importantly $D_1$ was chosen before $\phi$. On a subsequence with nonzero limit of $q_H$, choose $\phi$ maximizing the real incident exponent and orient the turn so the limiting modulus factor is nonincreasing. On a subsequence with limit zero, use the limiting direction of $q_H$ to choose a growing phase and orientation giving a strictly negative derivative of the exponent of size at least $c e^a |q_H|$ along the turn. Formula (5) allows the full turn and a small adjustment of its starting point. With (4), the [complete-turn inequality (5)](atomic-approaches-to-extra-poles.md) gives the contradiction exactly as there. This removes the second line of (1).

## 4. A group with two growing coordinates

Now $g=v-z+C_0$. We first exclude unbounded $A(H)$ in Section 2. This could only happen for $u\to r_j$. Here just the horizontal trace carries an incident exponential.

Choose the group of (2)–(3). The variable $h$ and the logarithm $x$ of the ratio parameter $s$ are defined by
$$
 R=2\sqrt{-\lambda XY}=e^h,\qquad s=R/(2X)=e^x,\qquad
 h=z+g/2+c_3,\qquad x=g/2+c_4
$$
with fixed choices of logarithms. In these two affine formulas temporarily replace $g$ by $p$ to obtain $h_p,x_p$. On the fixed disk the derivative of $h_p$ is $1+D_1/2+o(|D_1|)$, of magnitude comparable to $1+|D_1|$ since $\Re D_1>0$. Integration and Rouché give a point within bounded distance of $a$, say within $10$, where $h_p$ takes the value $h_p(a)$ adjusted in imaginary part by at most $\pi$ to the nearest multiple of $2\pi$.

We choose a regular disk close to this point. On the fixed disk $|p'|\le H^{M_3}$ for a fixed $M_3$ independent of $B$, by the real part estimate in Section 2. Inside a disk of radius $H^{-M_3-3}$ about the adjusted point we can find a disk of radius $H^{-L}$ free of actual discriminant zeros, taking $L>M_3+M_0+6$. This follows by deleting disks about those zeros and comparing areas. Take $B>L+10$ in Section 2, which is possible since $M_0,M_3$ were fixed independently of it. The logarithmic factors in $R_0$ there are absorbed by increasing $M_3$ by a fixed power. On the inner half of the regular disk an actual branch satisfies
$$
          g'=p'+O(H^{L-B})=D_1+o(|D_1|),\qquad |\arg R|=o(1)
$$
by (2) and Cauchy. Here we take the argument of $R$ near zero. Since $|D_1|\ge c/(H\log^2 H)$, both $h$ and $x$ are valid independent variables on smaller disks of radii bounded below by fixed inverse powers of $H$. More precisely, the derivatives in $z$ vary by a small relative amount, and $|dx/dh|$ is bounded above by a constant and below by $c H^{-2}$. Integrating along segments and applying Rouché gives the claimed disks. The physical zeros hold throughout them.

At the center write $x_*=x$, $K=|R|$, $r=|s|$. Then for $a_1=\Re z$ there,
$$
       a_1\asymp H,\qquad K/r=2 e^{a_1},\qquad r\ge c>0,\qquad
               \log K+|x_*|+|h|\le C H^{M_4}.                             \tag{6}
$$
The selected sheet need not itself have unbounded $\Re g$. Pass to a subsequence with $r\to\infty$ or $s$ tending to a finite nonzero limit.

The proof of (12)–(13) in the [single-inverse argument](no-inverse-over-an-exterior-sector.md) now applies with the following details. Use its amplitude $\mathcal A(x)$ and entire product $\mathcal B=(e^x-\alpha)\mathcal A$. Its only incident term in the amplitude is $\alpha/(e^x-\alpha)$. When $r\to\infty$, use the terminal ray extension there. In the finite nonzero case, choose the sign with $\Re(\alpha/s_{\rm lim})\le0$ and use the contour enclosing $\alpha$ of [Section 1 of the exterior pole proof](no-atoms-at-the-exterior-poles.md), separated from the saddle. In both cases the normalized angular integral of $\mathcal A$ is $O(e^{-c K})$ over the available small disk. The first uses $K/r=o(K)$ and $\sqrt{Kr}=o(K)$, the second uses the separate exact incident contour and the small remaining traces. The possible earlier turns cost only a polynomial in $H$ in log modulus by (6). The amplitude is holomorphic on a **fixed** neighborhood of $x_*$ with log upper bound $C(H^{M_5}+r)$, and
$$
       \log^+|\mathcal B(x)|\le C(H^{M_5}+e^{|\Re x|}+|\Im x|),
                \qquad \mathcal B(x)=\alpha\quad(e^x=\alpha).
$$

For the inverse-variable estimate take $N=\lfloor r e^{a_1/2}\rfloor$ and an available $x$ radius $4d$ with $1/d$ polynomial in $H$, shrinking to ensure $K/R(x)$ is bounded on that disk. Its derivatives on the smaller disk cost $O(d^{-1})$ and $O(d^{-2})$. The estimates (5)–(7) of the [angular integral lemma](two-growing-coordinates-unequal-rates.md) use $N/(K d^2)\le e^{-a_1/2} H^{O(1)}$ and $H^{M_5}+r=o(N)$, giving
$$
                \log|\mathcal B(x)|\le -c N a_1
                       \qquad (|x-x_*|\le d).
$$
In particular no uniform lower bound on the inverse disk radius was required. Compare to $x_0$ with $e^{x_0}=\alpha$ nearest in imaginary part. On the disk centered there of radius $L_0=\log r+a_1/4+C_5$, with sufficiently large fixed $C_5$, the upper bound is $C(H^{M_5}+r e^{a_1/4})$. As in Section 3 of the single-inverse proof the Green function with pole $x_*$ has value at least $a_1/(4L_0)$ at the center and is at most $\log(2L_0/d)$ on the small circle. Thus the maximum principle gives
$$
       \log|\alpha|\le C(H^{M_5}+r e^{a_1/4})
                     -\frac{c N a_1^2}{4 L_0\log(2L_0/d)} .
$$
This tends to $-\infty$ by (6). We conclude $A(H)$ is bounded on the positive real ray.

## 5. The bounded alternative

By Harnack applied to $\Re S$, all $\Re g$ are bounded on a smaller sector. Also all $|\Im g|=O(\log H)$ there. Indeed use the finite product estimate (1) of the horodisk proof on base disks of radius proportional to $H$, with a conformal disk coordinate of a fixed vertical strip containing the $g$ values. Within a concentric half disk each value is within bounded hyperbolic distance of one of the central values, hence within bounded Euclidean distance by the lower bound on the strip density. The estimate holds even at a critical center by approximation with regular centers. A chain of $O(\log H)$ overlapping disks from a fixed base to any point of a smaller sector gives the assertion, applying the estimate at each step to all values.

Therefore $v=z+O(\log H)$ throughout that sector. This supplies exactly the equal-slope input to Sections 3–4 of the horodisk proof. To clarify the domain, changing base to $h=(z+v)/2+\mathrm{const}$ preserves finite proper projection over a smaller cone by Rouché applied to the product over the sheets, as in its Section 1. In this coordinate $x=O(\log H)$ and all determinations are fixed. The polynomial discriminant count, angular estimates and symmetric-function return argument there only use these cone estimates. They yield convergent Laurent germs after a finite number of turns, excluded by the equal-order Laplace comparison. The original assumption of a finite projection is impossible. Exchanging coordinates completes the proof.

**What worked.** Polynomial approximation locates a group of actual branches with a controlled slope. In the finite-coordinate case the derivative of a measured field then gives a genuine inverse in the other variable. In the two-pole case a much smaller regular disk suffices because the angular integral estimate absorbs inverse powers of its radius.

**Where this stops.** The degree $m$ is fixed on the proposed component. The root comparison and separation do not bound an infinite number of sheets. The conclusion concerns distinct values in the covering disks and does not count physical obstacles.

[Checks](check_sector_clusters.py) test separation, the order of the derivative error and a family with many branch points inside an approximated group.
