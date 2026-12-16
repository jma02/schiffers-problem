# Variation along all common zero arcs in the fluid

Let $D\subset B_R(o)$ be a planar sound-soft obstacle with $C^2$ boundary and connected exterior, and $S=\max(1,kR)$. Prescribe any finite number $m\ge1$ of incident plane waves at wavenumber $k$. Use their total fields $U_1,\ldots,U_m$ for $D$. Choose any positive weights $w_1,\ldots,w_m$, normalized to sum to one. Write
$$
    F=(\sqrt{w_j}\Re U_j,\sqrt{w_j}\Im U_j)_{j=1}^m
                    \quad\text{as a vector in }\mathbb R^{2m}.
$$

Consider arcs $\Gamma$ **in the open exterior of $D$** on which all the $U_j$ vanish. Take regular analytic arcs, counting each geometric piece once. In particular this applies to every exposed portion of every matching competitor's wall in that open exterior, by Rellich's lemma. Such portions can be split into analytic arcs by using the nodal set of one nonzero real component. This follows locally from the analytic implicit function theorem at regular zeros and the finite branches at singular zeros. There is no assumption on the shape or arrangement of the competitors.

On an arc let $v=\partial_\nu F$ with either choice of unit normal. Record the direction $[v]$, identifying $v$ with any nonzero **real** multiple. Its length along the arc is
$$
    \ell_\Gamma=\int_\Gamma
         \frac{\sqrt{|v|^2|v'|^2-(v\cdot v')^2}}{|v|^2}\,ds,       \tag{1}
$$
where the prime denotes arclength differentiation. This is ordinary length of $v/|v|$ on nonzero pieces. At isolated common zeros cancel the common power in the analytic parametrization. The direction extends across the point and there is no jump to charge in (1). Identical vanishing of $v$ on an interval is impossible by Cauchy uniqueness. Sums over arcs mean the supremum over all finite collections of compact subarcs with no overlapping pieces.

**Theorem 1.** There is an absolute constant $C$ such that
$$
                  \sum_{\Gamma\ \mathrm{in}\ B_R(o)}\ell_\Gamma
                                 \le C S^2.                      \tag{2}
$$
The constant is independent of the number of waves, their angles, the weights, the number of material components and all boundary regularity constants. The estimate includes opposite and arbitrarily close incident directions. There is no limiting geometry or thin layer here.

In particular for two prescribed waves and **every** $a>0$,
$$
     \sum_{\Gamma\ \mathrm{in}\ B_R(o)}
       \operatorname{Var}_\Gamma
           \arctan\left(a\,\frac{|\partial_\nu U_2|}
                                  {|\partial_\nu U_1|}\right)
                                \le C S^2.                       \tag{3}
$$
At a vanishing denominator use the continuous value in $[0,\pi/2]$ after common cancellation. Thus the number of disjoint transitions from a ratio at most $1/(2a)$ to at least $2/a$, or back, is bounded by $CS^2/(\arctan 2-\arctan(1/2))$. One may also bound the sum of the absolute phase variations of either derivative alone, canceling its real factors at zeros, by applying (2) with just that wave. All estimates are deterministic.

To see (3), take weights proportional to $1,a^2$. The map sending the two real pairs of a unit vector to their respective lengths is nonexpanding for Euclidean distance. Its image lies in a quarter unit circle, whose arclength is the angle in (3). Applying this to curves proves the claim.

For **all** exposed portions in the entire open exterior, the [one-wave enclosure theorem](linear-one-wave-enclosure.md) gives a common containing disk of scaled radius $C S^2$ using just $D$ and the first pattern. Applying (2) at that larger scale gives $CS^4$ for their union. For a star-shaped reference with center $o$ the same argument gives $CS^2$ globally.

## 1. An inequality from the field on an enclosing circle

There is a version using no unspecified constants. Take any circle $\Sigma=\partial B_\rho(o)$ enclosing $D$ on which $F$ is not identically zero. Let $J_\Sigma$ be the number of distinct common zeros of its entries there, and $\ell_\Sigma(F)$ the length given by (1) with $F|_\Sigma$ in place of $v$. Write $j_{0,1}$ for the first positive zero of $J_0$. Then
$$
     \sum_{\Gamma\ \mathrm{in}\ B_\rho(o)}\ell_\Gamma
       \ \le\ \ell_\Sigma(F)+\pi(1+J_\Sigma)
                 +\frac{k^2 |B_\rho(o)\setminus D|}{j_{0,1}^2}.    \tag{4}
$$
The field on $\Sigma$ is determined by the full patterns and incident waves by the outgoing circular expansion. For a test independent of $D$ on the right one may replace the area by $\pi\rho^2$. The estimate also applies to any fixed real linear transformation of $F$ for which the trace is not identically zero, with the corresponding lengths and zeros.

Here and below integration over the sphere of real coefficient rows $c$ uses rotation-invariant area divided by total area. The radius of the sphere is immaterial when only signs are used. We use the elementary identity for nonzero vectors $u,v$,
$$
     \int {\bf1}_{(c\cdot u)(c\cdot v)<0}\,dc
             =\frac{1}{\pi}\arccos\frac{u\cdot v}{|u||v|}.          \tag{5}
$$
Indeed in their plane the two opposite sectors have total opening twice the angle, and the collinear cases follow directly.

Choose a finite collection of interior arcs. First restrict to compact subarcs on which $v$ is nonzero, splitting off common zeros and intersection points. We may take the pieces pairwise disjoint, losing arbitrarily little length, since different branches intersect only at common critical points. Partition each piece in order. For the real field $f=c\cdot F$, every strict change of sign of $c\cdot v$ between consecutive partition points forces a point inside that interval with $f=0$ and $\nabla f=0$. Indeed the tangential derivative is already zero there. Each counted point is distinct.

Let $N$ be the number of sign domains of $f$ inside the fluid disk, cutting at $\Sigma$. When $f$ is nontrivial, the number of selected singular points is at most $N$. For clarity, at a zero of order $h\ge2$ the leading harmonic polynomial supplies $2h$ alternating spokes. Join the ends in each open sign domain by an embedded tree, stopping spokes at the first contact, then contract the trees. The planar bipartite graph has the selected points and used sign domains as vertices. It has no two-edge face, by alternation at the selected points and degree at least four there. Euler's inequality gives $\sum (h-1)\le N$, as in [the planar graph proof](arbitrary-component-crossing-bound.md). The estimate applies to arbitrary finite selections. It is enough to count the domains used in this argument.

Every used domain reaching a nonzero arc of $\Sigma$ uses a different such arc. Every other domain has zero boundary values and area at least $\pi j_{0,1}^2/k^2$ by Faber–Krahn, testing with the restriction of $f$ to the domain. Truncation away from zero justifies the Dirichlet condition. Consequently the total partition count for this row is at most
$$
          1+\#\{f|_\Sigma=0\}
             +\frac{k^2 |B_\rho(o)\setminus D|}{\pi j_{0,1}^2}.   \tag{6}
$$

For completeness the integral of the distinct trace zero count on the right equals $J_\Sigma+\ell_\Sigma(F)/\pi$. To check this, split off the common zeros and normalize the analytic vector trace to unit length on each interval. It extends to each endpoint after canceling powers. On a constant interval rows orthogonal to the value have area zero. Otherwise the derivative of the normalized trace has only finitely many zeros. Discard the hyperplanes for these points and the endpoints. On every compact interval where the derivative is nonzero, rows orthogonal to both the unit vector and its derivative at some point have area zero. Cover by $O(1/h)$ intervals of length $h$. At each midpoint two orthogonal unit projections of such rows are $O(h)$, a set of area fraction $O(h^2)$ for fixed dimension, empty for small $h$ in dimension two. Exhaust the intervals. All remaining projected zeros are simple, so nested dense partitions count them by sign changes in the limit. Use partitions on the closed intervals with endpoint extensions, discarding the countably many hyperplanes for partition points. The counts are then nondecreasing. Integrating (5) and passing to the limit gives the stated identity by spherical polygonal length.

On the left of (6), (5) gives the sum of the spherical polygonal lengths divided by $\pi$. Refine, restore the omitted pieces by exhaustion and multiply by $\pi$ to get (4). This use of spherical area proves an inequality for every specified collection of waves and arcs.

## 2. Removing the dependence on the fields on the circle

We prove (2) by choosing a possibly different enclosing circle for each real row **before** integrating the partition count. This avoids any lower bound on the scattering of a standing wave. Translate and rescale to $o=0$, $k=1$, absorbing the constant phases by orthogonal rotations of the pairs. Put $p=2m$ and use the sphere $|c|=\sqrt p$ with normalized surface measure. Write
$$
    z_j=\sqrt{w_j}(c_{2j-1}-i c_{2j}),\qquad
                  f=\Re\sum_j z_j U_j .
$$
Let $\phi_j$ be the incident angles. In the outgoing expansion of the scattered field for wave $j$ write $a_{j,l}$ for the coefficient of $H^{(1)}_{|l|}(r)e^{il\theta}$. We use two uniform estimates,
$$
       \sum_l |a_{j,l}|^2\le C S^2,\qquad
       |a_{j,l}|\le e^{C S^2\log(2S)}(CS)^{|l|}/|l|!.              \tag{7}
$$
These are [the flux estimate (4)](current-and-two-wave-lists.md#1-the-scale-in-the-enclosure-bounds) and [the angular estimate (4)](counting-directions-at-one-point.md#1-the-estimates-at-a-point), using [Jonathan Ma's Appendix A](../../finite-list/one_wave_native.tex#L895).

With $h=|l|$ put
$$
 \begin{aligned}
 a_l&=\sum_j z_j a_{j,l},&
 b_l&=\sum_j e^{-il\phi_j}\Re(i^h z_j),\\
 A_l&=b_l+\overline{a_{-l}},&
 D_l&=(a_l-\overline{a_{-l}})/2 .
 \end{aligned}
$$
Then the angular coefficient of $f$ is
$$
   f_l=A_l J_h+D_l H_h^{(1)}
       =\tfrac12(b_l+a_l)H_h^{(1)}
         +\tfrac12(b_l+\overline{a_{-l}})H_h^{(2)} .               \tag{8}
$$
The normalization gives $\int c_i c_j\,dc=\delta_{ij}$. Hence $\int |b_l|^2 dc=1$ and $\int |a_l|^2 dc=2\sum_j w_j |a_{j,l}|^2$. In particular
$$
          P(c)=1+\sum_l 2^{-|l|}|A_l|,\qquad
                    \int P\,dc\le C(1+S).                         \tag{9}
$$
Choose one positive $h_0=\lceil C_0 S^2\rceil$ with $C_0$ absolute and sufficiently large. The second estimate of (7) gives $|a_{j,h_0}|\le1/10$ for every $j$. Thus $b_{h_0}+a_{h_0}$ has $L^2(dc)$ norm at least $1-\sqrt{2}/10$. One of its real or imaginary parts is a real linear functional $L(c)$ of coefficient norm at least $1/2$.

We will use
$$
           T(c)=S^2+\log P(c)+\log^+(1/|L(c)|),\qquad
                        \int T\,dc\le C S^2.                       \tag{10}
$$
Indeed a unit projection of the sphere of radius $\sqrt p$ has density proportional to $(1-t^2/p)^{(p-3)/2}$ on $|t|<\sqrt p$, by slicing the surface. Its density on $|t|\le1/2$ is bounded uniformly in $p\ge2$, since the unnormalized function is bounded above and below there by absolute positive constants. This bounds the integral of the last logarithm. Use (9) for the first logarithm. The hyperplane $L=0$ has area zero.

**Row estimate.** For $L(c)\ne0$ some circle of radius between $BS$ and $2BS$ has at most $CT(c)$ zeros of $f$ with multiplicities. Here $B$ is a sufficiently large absolute constant.

We give the details needed to apply [the quadratic circle proof](quadratic-crossing-count.md) to rows that can have very small incoming real part. Let $M=\sup_{BS\le r\le 2BS}|f|$. At radius $3BS/2$, pair (8) at $l=h_0$ with $H^{(2)}_{h_0}$ by the Wronskian. Its modulus is at least $2|L(c)|/(\pi r)$. The interior estimate bounds $|f_{h_0}|+|f'_{h_0}|$ by $CM$, while the Hankel recurrence bounds the Hankel function and first derivative by $\exp(C_B S^2\log(2S))$. Thus
$$
                M\ge |L(c)| e^{-C_B S^2\log(2S)} .                \tag{11}
$$

Take $r_*=64S$ and $N=\lceil K T(c)\rceil$ with $K$ sufficiently large depending on $B$, in particular $N\ge16\lceil r_*^2\rceil$. For $h\le N$ propagate $f_l$ from $3BS/2$ on $2S\le r\le2BS$ using its radial equation in $\log r$ for $(f_l,r f_l'/(h+2BS))$. The coefficient matrix is bounded by $C_B(h+S)$, giving
$$
           |f_l|+|f_l'|\le e^{C_B(N+S)}M .
$$
For $h>N$ use $|A_l|\le 2^h P(c)$ and the Bessel series, which gives
$$
  \sum_{|l|>N}e^{4\pi h}|A_l|
       \sup_{2S\le r\le2BS}\big((1+h)|J_h(r)|+|J_h'(r)|\big)
      \le P(c)\sum_{h>N}(C_B S/h)^h\le M .                         \tag{12}
$$
In the last comparison take $K$ large enough that $C_B S/h\le1/(4S)$ on the tail. Then $N\log(4S)$ absorbs $C_B S^2\log(2S)$, $\log P$ and $\log^+(1/|L|)$ in (11).

For clarity, the remaining high outgoing terms require the **relative** estimate in [Section 2 of the quadratic circle proof](quadratic-crossing-count.md#2-a-relative-bound-near-the-reporting-circle). Here is how its hypotheses enter. On $2S\le r\le r_*$ form $Z$ from the full coefficients $f_l$ through $N$, and above $N$ use
$$
          A_l J_h(r)+ D_l H_h^{(1)}(r_*) J_h(r)/J_h(r_*).
$$
Use the radial cutoff $\chi$ from zero to one on $2S<r<3S$. Then $f-\chi Z$ vanishes on the material and $r=r_*$. Its normal derivative coefficients $q_l$ at $r_*$ vanish through $N$. For $E=\|2\nabla\chi\cdot\nabla Z+Z\Delta\chi\|_2$, the normal derivative estimate (9) there gives
$$
        |q_l|\le 2^{2\lceil r_*^2\rceil+h+4} E,\qquad
           D_l=\frac{\pi r_*}{2i}J_h(r_*)q_l\quad (h>N).
$$
The contribution of the terms containing $D_l$ in $Z$ to $E$ is at most $E/2$ by the same absorption estimate there, whose geometric tail starts no earlier here. The other terms cost at most $e^{C_B N}M$ by the propagation and (12). Hence $E\le e^{C_B' N}M$. The bound for $J_h(r_*)$ from the series and $|H_h^{(1)}(r)|\le C(1+2h/r)^h$ now give on $BS\le r\le2BS$
$$
        e^{4\pi h}|D_l H_h^{(1)}(r)|
               \le e^{C_B''N} M [C'(S/h+S/r)]^h,\qquad h>N .
$$
The bracket is below $1/2$ by choosing $B$ and then $K$ large. The constant $C'$ in the bracket is absolute, as $r_*=64S$ is fixed independently of $B$.

The angular trace thus extends to $|\Im\theta|\le4\pi$ with bound $e^{C N}M$. At a real point of the annulus with modulus at least $M/2$, Jensen's formula in the angular variable with radii $2\pi,3\pi$ gives at most $C N$ zeros on a whole turn. This proves the row estimate.

For each row outside the excluded hyperplane, apply (6) at the circle supplied by the row estimate. Its area is at most $4\pi B^2 S^2$. Thus the count for any fixed collection of partitions is bounded by $C T(c)$. Only this measurable majorant and the partition count need be integrated. No selection of circles as a measurable function of the row is needed. Equations (5) and (10) now give (2) by the same length argument as before. $\square$

**What worked.** An interior change of sign of a normal derivative on a common zero arc costs a singular point of a real solution. Integrating this count measures length. The possible loss for a row nearly annihilating one high angular coefficient enters only through an integrable logarithm. The [algebra checks](check_common_zero_variation.py) cover the coefficient split, dimension-independent moments and two-wave angle estimate.

**What did not suffice.** A uniform lower bound for the real incident part of every mixture fails for opposite waves. The integrated estimate gives a bound on total variation for each fixed experiment. It supplies no positive lower bound on the variation a single extra wall must have, so it does not exclude every such wall.
