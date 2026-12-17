# Singularities of the reflection function on the rest of the wall

**Consequence for circles.** Let $D$ be any bounded sound-soft solid with $C^2$ boundary and connected exterior in the plane. If the only analytic pieces of its boundary are finitely many disjoint closed arcs or full components of **one circle** and the remainder contains no open analytic arc, then every one prescribed incident plane wave identifies $D$ against every admissible competitor, at every $k>0$. The center can lie anywhere, including on the unjoined wall.

For pieces of one ellipse the same holds if the closed focal segment is in the closed material and meets its boundary in a set of length zero. For a complete disk or ellipse use the [full boundary theorem](one-wave-and-a-meromorphic-schwarz-function.md).

We prove a more general version of [the partial boundary theorem](a-meromorphic-reflection-on-only-part-of-the-wall.md), whose notation and equation numbers we use. There the reflection function $S$ had to extend meromorphically through the remaining wall with no poles on it. Here is a weaker hypothesis.

**Theorem.** Retain the geometry, the nonempty unjoined remainder and (1) of that theorem. Require $S$ to be meromorphic on $E$ with only finitely many finite poles there, and holomorphic across the boundary except on a compact set $F$ of arclength zero in the unjoined remainder. Impose the following size condition near $F$. In a finite cover by regular local conformal charts $z=\chi(x+iy)$ with $y>0$ on the exterior side, take bounded intervals $I$ on the real edge and a small height $h>0$. The pieces of the real edge to be covered lie strictly inside those intervals. Take the charts large enough to evaluate the following suprema, avoiding all interior poles. Require
$$
  \int_I N(s)\,ds<\infty,\qquad
  N(s)=\sup_{\substack{0<y<h\\ |x-s|<y}}
                   \log(2+|S(\chi(x+iy))|).                       \tag{10}
$$
Then one prescribed wave suffices if $|\sigma|<1$, and any two distinct prescribed waves suffice for every $\sigma$. The competitor has no additional restrictions.

Any finite collection of wall poles passes (10). Near such a point with boundary parameter $s_0$, each point in the indicated cone has distance at least $c|s-s_0|$ from the pole by local bi-Lipschitz continuity of the chart. Thus $N(s)\le C+C\log^+(1/|s-s_0|)$ there. This applies to a circle with center on the boundary. For the ellipse the branch outside the focal segment is bounded at that segment. It extends locally through all wall points off the segment. Hence (10) also applies in this example. Condition (10) does not ask for any bound on $S'$.

## 1. Boundary limits and a harmonic bound for the last approach

Use the bordered surface of the partial boundary theorem and the same deletions of the poles and their reflections. **Keep** the interior critical points of $A,B$ that are regular points of the two meromorphic functions. There may be infinitely many. They cause no singularity in the diagonal identity (2), which uses differentials and never divides by them. The comparison at the punctures uses the same charts as before. We work with a nonaffine $S$ and at least one join since the other cases were already proved.

All compact path continuation arguments still hold in the open surface. At an ordinary unjoined limit outside $F$ the power sum construction of Section 2 there is made in the free **surface** coordinate even if one happens to arrive at a critical point. The slice is nontrivial by continuation to a growing incident ray. The argument principle and power sums give a common graph over a shorter edge interval as there. It cannot be constant by the opposite slice test and one-sided uniqueness. We may thus shorten again until its free plane coordinate is regular. Indeed the critical set is discrete on the interior disk and a continuous graph with boundary values in it on a whole interval would be constant there and hence constant inside. Use this smaller disk for the differentiated graph calculation in that proof. For an intermediate history passing through critical points, integration of the mixed equation uses the coordinate differential along the history, so the endpoint equations stay valid. The ordinary edge points at which the reflected coordinate has vanishing derivative form at most a countable set, since $S$ extends at each and is nonconstant.

The copies of $F$ and these extra exceptional points can be discarded in the radial limit argument. In detail, on the filled bordered surface take open boundary neighborhoods of their union with arclengths at most $2^{-j}$ in a smooth boundary metric. The harmonic extensions of their indicators have summable values at any fixed interior point by the bounded Poisson kernel there. Their sum is a finite positive harmonic function tending to infinity at every point of the union, by continuity of each indicator near such a point and regularity of the boundary. Its composition with a parameter disk has finite radial limits almost everywhere. This excludes all the exceptional limits. The bounded distance means and the ordinary edge argument therefore give (4) of the partial boundary proof with singular measures as before.

There is a positive harmonic function $D_0$ on the filled bordered surface, with integrable boundary data, such that near either copy of $F$ in any of the smaller charts
$$
          \sup_{y\le r<h}\log(2+|S(\chi(x+ir))|)
                            \le D_0(x+iy).                         \tag{11}
$$
We use the local chart as the argument of $D_0$ on the right. Extend $N$ by zero on the rest of the boundary, include both copies and sum the harmonic extensions over the finite cover. For $|s-x|<y/2$ the definition of $N(s)$ includes every point on the left of (11). The harmonic measure of this interval as seen from $x+iy$ is bounded below independently of $x,y$ in the smaller charts. For example use the half-disk of radius $2y$ centered at $x$ and compare its Dirichlet solution for this interval with the one in the full surface. Scaling gives a fixed positive lower bound. A constant multiplier and an added constant thus give (11). We only need this at small $y$, since the remaining terminal paths are compact.

The pullback of $D_0$ by either projection to the parameter disk has absolutely continuous representing measure. Indeed truncate the integrable boundary data at integers, take harmonic extensions and compose. These increasing bounded harmonic functions have absolutely continuous measures, and their masses converge to the value of the pullback at zero. The increasing limit measure is absolutely continuous. We can therefore add the two pullbacks to the harmonic function $L$ used in (5) of the partial boundary proof. Call the new majorant $L_1$. Its measure is absolutely continuous, which is all (5) requires.

## 2. Bounding the continued field without a derivative bound on the reflection

The remaining issue is the estimate at (6) of the partial boundary proof. In that estimate $t$ lies in the chosen deep lift of $P$, with $R=|A(t)|$ large, and the second endpoint $u$ may now approach $F$ on either side. Write $X=A(t)$ and $Y'=B(u)$ as before.

Choose the second path as a based loop of compact length $\ell\le\exp(C L_1)$ followed by a path from the same base $b$ in the final half to $u$. Here the length refers to a fixed compact core, including the cutoff circles for turns. The last path has a fixed access to the chart, a bounded segment at height inside the chart, and a descent along the vertical line of (11). Such choices follow by moving all boundary collar excursions back to the core first. The final access stays in the native half since it is connected and the deleted points there are finite. Therefore the native plane coordinate has bounded total variation on this last path. In both coordinates the **values** along it are bounded by
$$
                             T=\exp(C L_1).                        \tag{12}
$$
We can enlarge the constant so $T\ge 2$ and $\ell\le T$. The controlled coordinate is $A$ on the front and $B$ on the back. No estimate on the variation of the other coordinate follows from (12).

Here is a convenient way to separate the two paths. With translated base coordinates both zero, the diagonal formula (2) splits the solution into a horizontal and a vertical contribution. A horizontal trace $f$ with $f(0)=0$ contributes
$$
 {\cal H}f=f(X)+\int_0^X \partial_1 J_0(X-s,Y') f(s)\,ds,\qquad
                 J_0(X,Y')=J(XY'),
$$
along its horizontal history. The vertical contribution has the analogous formula with the coordinates exchanged. This follows either by integrating the rectangular formula by parts or by uniqueness for the equation with the two prescribed traces. In (2) the horizontal contribution is the integral from the base to $t$, and the vertical one is
$$
                -\int_b^u J((X-A(v))(Y'-B(v)))\,\omega(v).        \tag{13}
$$
Indeed the latter has zero horizontal trace and the given vertical trace. The loop part of (13) costs at most $\exp(C(1+\ell+\sqrt{(1+R)T}))$ by the compact estimates in Section 1 of the partial boundary proof. The remaining path uses the continued diagonal data at the base after the loop. These data are the sum of the native diagonal data and changes with small entire horizontal or vertical trace, by the loop decomposition there. In this decomposition the cost of the changes in the entire trace norms is at most $C\exp(C\ell)$.

**When the last half is the front**, the native horizontal trace and its first derivative are bounded on the final access by the physical edge estimates. The same is true up to a factor $C\exp(C\ell)$ for changes with entire horizontal trace. For each such term differentiate (2) with the second argument at the base. In arclength $v$ of the native $A$ path, the resulting Volterra equation for the density of $\omega$ has a kernel bounded by
$$
               CT\exp(C\sqrt{T(v-v')})\qquad (0\le v'\le v).
$$
Indeed differentiation uses $dA$ only and the earlier value $B(v')$ has modulus at most $T$. In the supremum norm weighted by $\exp(-K T v)$ the integral operator has norm at most $C\int_0^\infty e^{C\sqrt x-Kx}\,dx<1/2$ for fixed large $K$. The length of this access in $A$ is bounded. Consequently the total variation of $\omega$ is at most $\exp(C(\ell+T))$. Insertion into (13) gives log cost at most
$$
                      C(1+\ell+T+\sqrt{(R+T)T}).                 \tag{14}
$$
For a change with entire vertical trace use the vertical rectangular contribution directly. The integration path for this contribution alone can be taken straight from zero to $Y'$ by entireness. This gives (14) again, without any length cost from the original $B$ path.

**When the last half is the back**, the native vertical trace and all changes entire in the vertical coordinate are bounded up to $C\exp(C\ell)$ along the controlled $B$ path. Thus (14) follows for them directly. For the other changes let $f$ denote their entire horizontal trace. Use [the primitive formula of Section 1](../scratchpad2/rational-no-centered-pole.md) on $|Z|\le 2T$,
$$
 V(Z,b)=f'(Z),\qquad
 d_v V(Z,v)=-\lambda\left(\int_{A(v)}^Z V(\xi,v)\,d\xi\right)dB(v).
$$
The inner integral is along a straight segment inside the disk. The primitive from $A(v)$ to the horizontal argument solves the mixed equation with zero diagonal and the prescribed trace, hence represents this change. Its initial derivative bound is $\exp(C(1+\ell+\sqrt T))$ by Cauchy's estimate. The norm of the primitive operator is at most $4T$, and $B$ has bounded total variation. Gronwall gives $\sup|V|\le\exp(C(1+\ell+T))$. Taking its primitive to zero bounds the needed vertical trace. The vertical rectangular contribution on the controlled path gives (14). This step does not differentiate $A$.

Finally subtract the full incident plane. The subtracted vertical plane trace can also be integrated on a straight segment, and the horizontal scattered trace at $P$ is small as before. For clarity, for a field with nonzero base value the horizontal and vertical rectangular contributions have the additional subtraction of the base value times $J_0(X,Y')$. This term has log cost $O(1+\sqrt{RT})$. Thus the log of one plus the modulus of the remainder has bound
$$
                       C(1+T+\sqrt R+\sqrt{(R+T)T}).
$$
If $H>C_1(L_1+V_{\rm poles})$, where $V_{\rm poles}$ is the weighted second Green sum called $V$ in (5) of the partial boundary theorem, (12) gives $T\le R^{1/4}$ for sufficiently large $C_1$. Here $H=\log R+O(1)$. The bound cannot match the growing sign with $|\Re(\alpha X)|\ge|\alpha|R/2$. This proves (6) also near $F$. Away from these patches the original estimates apply.

This establishes (5) with $L_1$. All subsequent comparisons take place on fixed lifts of interior punctures with compact accesses, so they are unchanged. In particular the square integrable majorant for the logarithm in Section 4 there comes from its own bounded imaginary part and does not require square integrability of $L_1$. In the last physical argument, paths and local contact charts may avoid the discrete critical set in the open halves, since each compact subpath meets only finitely many critical points. The approach to $Q$ has the same meromorphic chart as before. This proves the theorem.

**What worked.** The original variation estimate could charge an uncontrolled length to a path with bounded image. In (13) either the diagonal density can be estimated using just the native coordinate, or an entire trace permits straight integration in the other one. The logarithmic size condition then supplies an absolutely continuous error measure.

**Limitations.** The proof still requires a common $S$ on the exterior, finite interior pole count, and continuation through almost every unjoined point. The [checks](check_singular_reflection.py) cover the cone bound, the kernel norm and the two characteristic formulas on polynomial data.
