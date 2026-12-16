# When the added material collapses onto the changed wall

In the plane let $W$ be a closed $C^2$ Jordan solid. Write $t$ for signed distance to its boundary, positive outside. Scale lengths by the prescribed wavenumber so $k=1$. Compare the two admissible sound-soft configurations
$$
                           K_n\cup A_n,\qquad W_n\cup A_n
$$
using closed material. Assume the individual solids have $C^2$ boundaries and connected exteriors. Each $A_n$ is disjoint from $W_n$ with no uniform separation required. For fixed $d>0$ and $\epsilon_n\downarrow0$ suppose
$$
   K_n\subset\{t\le-d\},\qquad
   \{t\le-\epsilon_n\}\subset W_n\subset\{t\le\epsilon_n\},\qquad
                      A_n\subset\{|t|\le\epsilon_n\}.               \tag{1}
$$
There is no convergence assumption on $K_n$ or on any boundary derivatives. In particular this is different from a layer shrinking to a [separate curve outside the wall](two-waves-through-a-layer-around-an-arbitrary-wall.md).

Fix any **two distinct** incident directions, including opposites, or just one direction. For the first configuration let $F_n$ be the real column of the real and imaginary parts of the total fields. Its length $m$ is four or two. Write $F_W$ for the corresponding column of $W$ alone and $g=\partial_\nu F_W$ on $\partial W$, with $\nu$ outward. Take a small fixed closed disk $B$ in a thin inner collar $-l<t<0$ with $l<d/2$, leaving room for its fourfold enlargement in that collar. Put
$$
                      h_n=\max_B |F_n|.
$$

**Theorem.** Suppose all the prescribed far-field patterns match for every $n$. The numbers $h_n$ are positive and bounded. After extraction $F_n/h_n$ converges on compact subsets of the inner collar to a nonzero Helmholtz column $V$ with zero Dirichlet trace on $\partial W$. Write $q=\partial_\nu V$ there.

* If $h_n\to h>0$, there is a single scalar at each boundary point such that
$$
                              hq=\beta g,\qquad 0\le\beta\le1 .     \tag{2}
$$
* If $h_n\to0$ with $\epsilon_n\log(1/h_n)\to0$, then
$$
                   q=\beta g,\qquad \beta\ge0\quad\text{where }g\ne0.
                                                                        \tag{3}
$$
The same holds for $h_n\to0$ at **any rate** on an open patch with the vertical section condition below.

Where either relation holds on an open arc the $m$ entries of $V$ are real linearly independent. In particular along this subsequence
$$
             \inf_{|c|=1,\ c\in\mathbb R^m}\max_B |c\cdot F_n|
                                \ \ge\ c_* h_n                     \tag{4}
$$
for a constant $c_*>0$ and all sufficiently large $n$. Thus a solution appreciably larger than the weakest combination is an obstruction, even if the coefficients change with $n$.

The optional section condition in a graph chart with wall $y=f(x)$ and exterior above is that near the patch each occupied vertical section of **$A_n$ only** is an interval $[f_n(x)-p,f_n(x)+q_0]$. Here $p,q_0\ge0$, the graphs $f_n$ are uniformly Lipschitz, $|f_n-f|\le C\epsilon_n$ and $\min(p,q_0)\ge c_0\max(p,q_0)$ with fixed $c_0>0$. More generally allow (1) of the [radial interval estimate](arbitrarily-many-radial-intervals.md) with $s=C'\epsilon_n$ large enough in proportion to $\epsilon_n$. The graphs may lie strictly outside the wall. There is no radial section condition on $W_n$.

**One-wave consequence at all pairs of circular radii.** In (1) let $W=\overline B_b$ and suppose for any $0<a<b$ and $\eta_n\to0$,
$$
                \overline B_{a-\eta_n}\subset K_n
                            \subset\overline B_{a+\eta_n}.
$$
If a single prescribed plane wave matches, then
$$
                     \liminf_n \epsilon_n\log(1/h_n)>0 .            \tag{5}
$$
Consequently even one wave distinguishes the two configurations for all sufficiently large $n$ if there is a normal segment from $t=-\epsilon_n$ to $+\epsilon_n$ with clearance $w_n>0$ from $A_n$ satisfying $\epsilon_n^2/w_n\to0$. The location may vary. Alternatively a patch with the section condition alone suffices, without a gap bound. There is no nonresonance hypothesis on $a,b$. In particular these conclusions include the circular crossing of orders 1 and 20 when the added layer is at the **outer zero itself**.

## 1. Inner and outer limits

Use matching and Rellich's lemma. The total fields of the smaller configuration vanish on $\partial W_n$, and on the outside of $W_n\cup A_n$ they coincide with the fields for that larger configuration. Inside a fixed collar, $F_n$ solves the Helmholtz equation right through $\partial W_n$ because $K_n$ stays away and $A_n$ is disjoint. For each $n$ the neighborhood where this holds may be very thin.

We give some details on the estimates, always taking $l$ sufficiently small that $t$ is $C^2$ with bounded Laplacian. Outside $W$ on compact sets, the fields for $W_n\cup A_n$ converge to those of $W$. Indeed [the exterior bound](unrestricted-planar-enclosure.md) and [uniform doubling](planar-doubling-along-fluid-paths.md) give compactness there by finite chains and interior estimates. Outgoing differences from the incident waves stay outgoing in the limit by representation on a fixed circle. To see the zero trace, extend the fields for $W_n\cup A_n$ by zero through this material. Their modulus is a subsolution of $(\Delta+1)u\ge0$, including through the boundaries by convex truncation. Comparison from $t=-\epsilon_n$ to a fixed outer edge of the collar gives
$$
                         |F_n^{\rm out}|\le C(t+\epsilon_n)
                         \quad(-\epsilon_n\le t\le l),              \tag{6}
$$
where the superscript denotes this zero extension. For instance with $L=l+\epsilon_n$ use a large fixed multiple of $2(t+\epsilon_n)/L-(t+\epsilon_n)^2/L^2$. Its negative second derivative dominates the first derivative and value terms. The maximum principle holds on a thin collar by a strictly positive supersolution such as $\cos(2t)$. This identifies the limit, so no extraction is needed on the outside.

The entries of $F_W$ are independent. Otherwise some nonzero complex combination of the total fields would have zero real part. The real incident part tends to zero at infinity, so vanishes identically by squared averaging of finite exponentials on generic rays. The outgoing combination with zero real part is then zero by radiation and Rellich's lemma. Yet the incident combination cannot vanish on $\partial W$. Two nonzero terms would put the connected closed wall in a line, by constancy of their phase ratio. This also proves independence for opposite incidences. No nonzero real row of $g$ can vanish identically on an open subarc, by boundary Cauchy uniqueness.

In particular every fixed nonzero real projection of the smaller fields has the doubling estimate in every free disk by the sequential result in Section 1 of the doubling proof. Its limiting solution outside a large circle is nonzero. Also $h_n>0$ by continuation. Normalize by $h_n$. Doubling propagates boundedness on compact subsets of $-2l<t<0$ from $B$; take $2l<d$ and within the tubular radius. Interior convergence after extraction gives a solution $V$ of norm one in the indicated supremum on $B$. Inside $W_n$ compare from $t=-l$ to the zero boundary using the reflected quadratic barrier. It gives
$$
          |F_n|/h_n\le C(\epsilon_n-t)
                    \qquad (X\in W_n,\ t\ge-l).                     \tag{7}
$$
This proves the zero trace and uniform boundedness up to the moving boundary from inside. The limit $V$ is $C^1$ up to the wall by local boundary regularity for the Dirichlet condition on $C^2$ graphs.

## 2. Comparing the normal derivatives without differentiating a moving graph

Fix a real row $c$ and put $v_n=c\cdot F_n$. Work in the collar. Denote by $b_n$ the derivative of $v_n$ on $\partial W_n$ in the outward normal of $W_n$. The same derivative is obtained from either side. Write $v_n^{\rm in}$ for its restriction inside $W_n$ extended by zero, and $v_n^{\rm out}=c\cdot F_n^{\rm out}$. Then, in distributions on the collar,
$$
 \begin{aligned}
       -(\Delta+1)v_n^{\rm in}&=b_n\,dS_{\partial W_n},\\
            (\Delta+1)(\pm v_n^{\rm out})_+
                          &\ge (\pm b_n)_+\,dS_{\partial W_n}.
 \end{aligned}                                                       \tag{8}
$$
The first equality is Green's formula with zero trace. For the second, the distribution on the left is a nonnegative measure by convex truncation. On the relatively open part of the wall where $\pm b_n>0$ the signed solution is positive just outside, so Green's formula there gives exactly the displayed density on the wall. Nonnegativity on the rest proves the inequality. This argument works with any number of other components and interior zeros.

By (7), $v_n^{\rm in}/h_n$ tends in local $L^1$ to $c\cdot V$ on the inside extended by zero. Consequently
$$
                (b_n/h_n)\,dS_{\partial W_n}\ \longrightarrow\
                         (c\cdot q)\,dS_{\partial W}               \tag{9}
$$
in distributions. If $h_n\to\infty$, testing the inequalities in (8) on nonnegative compactly supported functions and using (6) shows that the limit in (9) is zero for every row. This contradicts Cauchy uniqueness and $\max_B|V|=1$.

If $h_n\to h>0$, (6) and compact convergence give local $L^1$ convergence of the outer positive parts to $(\pm c\cdot F_W)_+$ extended by zero through $W$. On any arc where $c\cdot g>0$, in a sufficiently small collar the outside positive part equals the solution for the plus sign and zero for the minus sign. Thus (8)–(9), tested on nonnegative functions there, give
$$
                   0\le h c\cdot q\le c\cdot g.                     \tag{10}
$$
The reversed inequalities hold where $c\cdot g<0$. Since the zero set of each nontrivial row of $g$ has no interior, continuity gives $h c\cdot q=0$ wherever that row is zero. For all $c$ these inequalities are exactly (2).

## 3. When the field in the disk tends to zero

Fix $c$ and an interval where $c\cdot g$ is strictly positive. Work locally on compact subintervals. We first establish the outer sign estimate
$$
                   v_n^{\rm out}\ge c_1 t
           \qquad (D\epsilon_n\le t\le l_1)                         \tag{11}
$$
with $D$ large and $l_1$ small, both fixed. On $t=2\epsilon_n$ the difference from $c\cdot F_W$ is $O(\epsilon_n)$ by (6), and on $t=l$ it is $o(1)$. Between these curves compare its modulus to $C\epsilon_n\cos(2(t-2\epsilon_n))$ plus an $o(1)$ multiple of the quadratic barrier starting at $2\epsilon_n$. This gives an error $O(\epsilon_n)+o(1)t$. The first order boundary expansion yields (11).

We need only
$$
               (-v_n^{\rm out})_+/h_n\ \longrightarrow\ 0
                    \quad\text{in local } L^1                      \tag{12}
$$
near the interval. In fact (8) for the minus sign then gives $c\cdot q\ge0$ by (9). Holding at every point where $c\cdot g>0$, and for every $c$, this implies (3) by inclusion of the corresponding half-spaces. In detail, at a point where $g\ne0$, perturb each vector perpendicular to $g$ and its negative by a small positive multiple of $g$, then let that multiple decrease to zero.

First suppose $\epsilon_n\log(1/h_n)\to0$. In a local graph chart $y=f(x)$, outside above, put $Y=y-f(x)$. The negative part $u=(-v_n^{\rm out})_+$ is supported in $|Y|\le C_2\epsilon_n$ near the graph, by (1) and (11). On any smaller chart $a_0<x<b_0$ in this sign interval compare $u$ to
$$
 C_3\cos(\lambda Y/\epsilon_n)
   \big(e^{-\mu(x-a_0)/\epsilon_n}+e^{-\mu(b_0-x)/\epsilon_n}\big)
$$
in that strip. The horizontal ends in the $Y$ coordinate can be placed a little beyond the support. Choose $\lambda>0$ small so the cosine is at least $1/2$ and $\mu>0$ small compared with $\lambda/(1+\sup|f'|)$. After division by each term and multiplication by $\epsilon_n^2$ the Laplacian is bounded above by
$$
        \mu^2-\lambda^2(1+(f')^2)
         +2\mu\lambda|f'\tan(\lambda Y/\epsilon_n)|+O(\epsilon_n).
$$
This is strictly negative, so comparison holds for large $n$. Thus $u$ is exponentially small on compact subintervals, proving (12).

Now allow arbitrary loss but assume the section condition on the patch. We check the needed hypotheses of [Sections 1–4 of the local interval estimate](arbitrarily-many-radial-intervals.md). When applying that estimate use the **physical** $v_n$ on the fluid of $K_n\cup A_n$, with zero extension only in $A_n$. The moving wall $\partial W_n$ is an interior zero of this solution. This distinction permits the doubling chains to go through that wall.

Take $s=C'\epsilon_n$ sufficiently large in proportion to $\epsilon_n$. Use vertical heights relative to the fixed graph $f$. From (6)–(7) we have a uniform undivided bound near the graph, and a uniform bound on $|v_n|/h_n$ for $Y\le-6s$ in that neighborhood. The lower compact limit is $c\cdot V$. The upper compact limit has positive vertical derivative and the lower bound (11) holds for $Y\ge Ds$ near the line after increasing $D$. The sequential doubling estimate applies to $v_n$ as established in Section 1. With $H=\log(1/h_n)$ we may assume $H\ge\kappa/s$ on a subsequence for fixed $\kappa>0$, since the remaining case $sH\to0$ was just proved. The same comparison as above for $(-v_n)_+$ in the strip $-16s\le Y\le 2Ds$ now includes a term $C h_n\cos(\lambda Y/s)$ from the lower edge. This yields the exponentially small upper bound (2) of the local estimate.

For clarity about coordinates, the strip edges here are shifted by $f(x)$. On all the boxes of width $o(s)$ in that proof their shifts change by $o(s)$, and the targets of the chains at $Y=-8s,3Ds/2$ retain their margins. The section estimates inside the boxes use the actual graph $f_n$ in the Lipschitz cones and vertical intervals. Increase $C'$ initially so $|f_n-f|\le s$ and all material has $|Y|\le s$. The lower chains end in the region of (7), the upper chains in (11). Harnack uses a positive cosine on the short chart in place of the radial solution. These are the curved strip changes in [Section 4 of the layer proof](a-layer-following-a-smooth-nonanalytic-curve.md). They require only bounded first and second derivatives of $f$. We obtain $(-v_n/h_n)_+\le s^{-A}$ locally throughout the strip for a fixed $A$. The outer negative part divided by $h_n$ is bounded by this quantity and vanishes off the strip near the interval. A power bound alone would not imply (12).

To finish, apply the disk mean argument directly to $u_n=(-v_n^{\rm out})_+/h_n$. These subsolutions are zero off a band of width $O(s)$ in the chart. If $u_n$ has a positive value $m$, average on a disk of radius $B_0s$ about that point with $B_0$ so large that the band occupies less than one quarter of the disk. The mean inequality with defect $O(s^2)\sup u_n$ forces a value at least $2m$ on that disk. From any starting value bounded away from zero on a compact subinterval, $O(1+|\log s|)$ steps would exceed the power bound while traveling $o(1)$. This proves (12), even locally uniformly, and completes the proof of (3).

## 4. Independence and the circular case

On any open arc of validity of (2) or (3) take a smaller interval where $g\ne0$. The vector $q$ cannot vanish throughout any open subinterval, since then every entry of $V$ would have zero Cauchy data there. Hence there is an open subinterval where the scalar relating them is positive. A dependence among the entries of $V$ would give the same dependence among the entries of $g$ there, impossible by Section 1. Compactness of the real unit sphere now gives (4) by uniform convergence on $B$.

For the circular case take just one wave. Passing to a subsequence, the normalized fields converge on the whole open annulus $a<|X|<b$ by doubling along compact paths. The inner trace is zero. Indeed in a small collar of radius $a$, compare the normalized modulus, extended by zero through $K_n$, with a quadratic barrier starting at $a-\eta_n$ and using the bounded values on a fixed circle of radius larger than $a$. This is the same argument as in (6). Thus the limit belongs to the annular Dirichlet eigenspace. Its outer normal derivative, written as a complex function $Q=q_1+iq_2$, is a nonzero trigonometric polynomial by angular separation and Cauchy uniqueness. Orders $|m|>b$ are excluded by the angular part of the Dirichlet energy.

By contrast, for $G=g_1+ig_2$ from the disk and any nonzero trigonometric polynomial $Q$,
$$
                       \overline Q G-Q\overline G
                    \quad\text{cannot vanish on an open arc}.       \tag{13}
$$
Indeed $G$ is analytic. Its Fourier coefficients for incident angle $\theta_0$ are $-2i\,i^{|m|}e^{-im\theta_0}/(\pi b H^{(1)}_{|m|}(b))$ by the Wronskian. As shown in [Section 1 of the disk derivative calculation](a-thin-layer-with-one-opening.md), as $m\to+\infty$ the consecutive ratio in modulus tends to zero and $\overline{G_{-m}}/G_m=(-1)^m(1+o(1))$. Taking the highest index $l$ in either $Q$ or $\overline Q$, divide coefficient $m+l$ of the expression in (13) by $G_m$ and use both parities. Vanishing would force both top coefficients to be zero.

A positive limit of $h_n$ contradicts (13) by (2), and a subsequence with $h_n\to0$ and $\epsilon_n\log(1/h_n)\to0$ contradicts it by (3). This proves (5). Under the section assumption (3) gives the contradiction even for exponential decay. For a clear passage doubling crosses in $O(1+\epsilon_n/w'+|\log w'|)$ steps with $w'=\min(w_n,\epsilon_n)$, using clear disks of radii comparable with $w'$ near the passage and increasing the radii geometrically away from it. The wall $\partial W_n$ does not obstruct these disks for the smaller configuration. This cost is $o(1/\epsilon_n)$, contradicting (5). In fact (5) forces the best clearance over all normal segments to be $O(\epsilon_n^2)$ along any such matching sequence. Otherwise one could take a subsequence with clearance divided by $\epsilon_n^2$ tending to infinity.

**What worked.** The signed flux on the moving zero wall is controlled by two nonnegative measures from the exterior. Its weak limit can be computed using only the values on the inside. In the small-signal case it suffices to control the negative part **outside** the moving wall. The normalized inside field can have a nonzero derivative even though its trace is zero.

**What remains.** With arbitrary material the inner field may be exponentially small relative to the layer thickness. For general limiting walls the normal-derivative proportionality is necessary and does not by itself give a contradiction.

[Checks](check_layer_on_wall.py) test the signs in (8), the cutoff comparison and the two Fourier parities in (13).
