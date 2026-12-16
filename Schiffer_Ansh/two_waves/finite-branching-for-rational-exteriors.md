# Allowing arbitrarily many finite branches of a competing wall

Let the exterior of a planar sound-soft Jordan solid $D$ have a regular univalent parametrization on the closed unit exterior
$$
           f(v)=a v+b+\sum_{j=1}^N\frac{c_j}{v-p_j},\qquad
       a\ne0,\quad c_j\ne0,\quad 0<|p_j|<1
$$
with distinct poles. Fix $k>0$ and **one** traveling incident plane wave. Competitors are bounded sound-soft solids with $C^2$ boundaries and connected exteriors.

By a finite-valued continuation on a connected parameter domain we mean that the function germ solves a monic polynomial with meromorphic coefficients there. We can take its irreducible factor over that field. Equivalently the ordinary local branches permute under continuation off a discrete set and their symmetric coefficients extend meromorphically across that set. There is no uniform degree bound in the results below.

**Theorem 1.** Suppose a matching competitor has a regular analytic Jordan boundary component with interior conformal map $P$. If $P$ has a finite-valued continuation on the sphere outside a compact totally disconnected subset of the open unit exterior, that component must be $\partial D$. Hence one wave gives uniqueness against every competitor all of whose components have this property.

For example the class permits
$$
                P(z)=z+\epsilon\sqrt{\sin(z-2)} .
$$
Choose either branch on a neighborhood of the closed unit disk. The nearest zero of $\sin(z-2)$ has distance $\pi-2>1$ from zero. For sufficiently small nonzero $\epsilon$ the derivative of the perturbation has modulus less than one on a slightly enlarged disk, giving regularity and injectivity by integration on line segments. The continuation has infinitely many branch points and satisfies a quadratic equation with entire coefficients. The only deleted point needed in Theorem 1 is infinity.

**Theorem 2.** Suppose instead $P$ has a finite-valued continuation on the annulus $1<|z|<R$, $1<R<\infty$, starting in a collar of the unit circle. The coefficients of its minimal monic polynomial over the meromorphic functions on that annulus must continue holomorphically across a dense open subset of the outer circle. In particular a natural boundary for the resulting finite collection of branches is impossible.

We also prove local versions. The two characteristic coordinates of a reached zero arc may be nonconstant finite-valued functions $Z(q),W(q)$ on a compact connected Riemann surface outside respective disjoint compact totally disconnected sets. They must then be algebraically dependent and the arc lies on $\partial D$. At a Jordan edge where one coordinate is regular on a neighborhood, a finite-valued other coordinate must continue on a dense open subset, in the precise sense of Section 4.

For Theorems 1 and 2 take $Z=P(q)$ and $W=\overline{P(1/\bar q)}$ on an annulus about the original rim. Equality of far fields gives the complex zero on a reached germ of the arc for the total field and its physical conjugate, via the connected exterior of the competitor. See [the boundary access in Section 4](rational-exteriors-and-algebraic-arcs.md). At the outer edge of Theorem 2 the second coordinate uses the original analytic map inside the unit disk.

## 1. The list to continue

We use the [single-valued proof for disconnected singularities](rational-exteriors-and-disconnected-singularities.md), abbreviated below by referring to its numbered formulas. In the independent physical coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$ put
$$
        X=f(v)=Z(q),\qquad Y=B(u)=W(q),\qquad B(u)=\overline{f(\bar u)}.
$$
In $t=1/v$ and $u$ remove the poles of $f(1/t)$ and $B(t)$. Remove their exceptional values and critical values in the corresponding physical planes as in that proof. All these lists are finite. The zero germ continues along paired lifts off these exceptions.

Retain **all distinct $v$ germs reachable from the chosen germ**, forgetting duplications from the choices of $u$. There are only finitely many since both coordinate functions are finite-valued. Their monic polynomial will be denoted by $Q(q,V)$. Each ordinary root can be used with at least one determination of the second coordinate. In continuing the zeros we keep the histories giving that choice.

Here are the details of this selection. Off the two deleted sets and a locally discrete set we have finite unbranched coverings, by removing coefficient poles, discriminant zeros of the square-free equations and inverse images of exceptional values. No reached branch is constant since the initial coordinates are nonconstant. The remaining base is connected by planar detours. Continuation on all loops permutes the chosen list, giving single-valued holomorphic coefficients there. At discrete exceptions where the original equations are meromorphic the roots have at most pole growth by the monic root bound, including the inverse equation for $f$. The coefficients thus extend meromorphically. The list for $v$ extends in this sense also through the deleted set for $W$ away from the one for $Z$. Indeed at ordinary points of the equation for $v$ its possible roots are single-valued on a small disk. Removing the totally disconnected set and the locally discrete exceptions leaves it connected, so the same subset is used there. At the remaining discrete singularities of the equation for $v$ apply the same root bound. One can use paths in the original domain for this argument. The symmetric statement holds for $u$.

At an edge as in Theorem 2 work first in the outer annulus on which $W$ is regular. Take the union of lists over all continuations of the initial germ within that annulus, deleting exceptional points as above. Only the branches reachable in that annulus enter Theorem 2. A factor that is irreducible on a larger domain can split on the annulus.

Two facts are used repeatedly.

* When $W$ is ordinary on a disk, branches of $Q$ cannot have poles at isolated points of that disk where its coefficients are meromorphic. Otherwise a local power parametrization gives a path to a growing exterior ray of $X=f(v)$ with the second variable on a fixed regular chart, contrary to (2) of the single-valued proof. Thus $Q$ has holomorphic coefficients there. We can shrink to a disk on which every needed branch of $W$ and every corresponding inverse $u$ has such a chart. The finitely many possible determinations of the parameter functions on this disk need not give finitely many determinations of the field.
* On the large exterior branch, if the length of a compact path representing the two lifts is at most $L$, and the second lifted coordinate and its reflected coordinate have sizes at most $S$ at their ends, $S\ge1$, a zero is impossible if
$$
             \frac{|\Re(\alpha X)|}
               {1+L+S+\sqrt{(1+|X|)(1+S)}}\longrightarrow\infty,
                       \qquad \alpha=ik\bar d/2 .                           \tag{1}
$$
Here $d$ is the unit complex direction. This is precisely the incident comparison (2) of the single-valued proof using either sign. Paths after the compact portions have bounded terminal turns in their end charts.

We will need two changes to the single-valued proof. A product of inverse roots can be small when some individual values are large. Also one branch may extend through a point where other branches remain singular.

## 2. Simultaneous control of all roots

Let $v_i$, $1\le i\le l$, denote the roots of $Q$. We need two estimates, both expressed in a running coordinate $w$.

1. On a full exterior $|w|>r_0$ with $W$ finite-valued and meromorphic through infinity, the coefficients of $Q$ extend meromorphically to infinity if they are meromorphic on that exterior. Here meromorphic through infinity for a finite-valued function means that its defining monic polynomial has meromorphic coefficients there.
2. On the unit disk with $W$ staying on fixed regular charts throughout, the roots satisfy
$$
                           |v_i(w)|\le C(1-|w|)^{-C}.                       \tag{2}
$$
The disk can parametrize a small Jordan patch via a conformal map. Take zero to an ordinary basepoint. Constants in (2) may depend on the patch and the selected continuations.

For the exterior, first increase $r_0$ so the second equation has ordinary values everywhere on the finite exterior. This is possible by local power expansions of algebraic branches at infinity. By Section 1 the coefficients of $Q$ in either case are holomorphic on the domain considered. Set $M(r)$ equal to the maximum of $2$ and the moduli of all roots up to radius $r$, starting on a fixed inner circle $r_1>r_0$ in the exterior case. Put $H(r)=\log M(r)$. If the first assertion fails then $H(r)/\log r\to\infty$, since at least one holomorphic coefficient has an essential singularity, and its Laurent coefficients give lower bounds for its maximum. If the second assertion fails, $H(r)/\log(1/(1-r))$ is unbounded as $r\to1$. The maximum of the root moduli is continuous and obeys the maximum principle by local power factorizations, including at branch points. For large $H$ the maximum can therefore be taken on the outer circle.

Select arbitrarily large $H=H(r)$ with $M(r')\le e M(r)$ at the following enlarged radius:
$$
 \begin{array}{lll}
     r'=r\exp(H^{-2}),& D_0=H^2 &\text{on the exterior},\\
     r'=r+e^{-H/10}<1,& D_0=e^{H/10} &\text{on the disk}.
 \end{array}                                                               \tag{3}
$$
For the exterior, failure indefinitely forces $H$ to diverge at finite log radius by summability of the squared reciprocals. For the disk start where $e^{-H/10}/(1-e^{-1/10})<1-r$. Iterated failure increases $H$ by at least one each time and uses at most that total distance, again impossible.

**Choosing an angle without separating the roots.** Put $M=M(r)$ and $\gamma=\alpha a$. Consider the holomorphic power sum
$$
                        S_2(w)=\sum_{i=1}^l(\gamma v_i(w))^2.
$$
Some root at some ordinary point up to radius $r'$ must have a large real part after multiplication by $\gamma$. We need this point separated from the enlarged circle. In fact, up to $r_2=(r+r')/2$, there is a root with
$$
                         |\Re(\gamma v_i)|\ge M^{3/4}.                       \tag{4}
$$
Otherwise $|\Im S_2|\le C M^{7/4}$ up to $r_2$. At a point of maximum root size on $|w|=r$,
$$
        \Re S_2=2\sum_i(\Re(\gamma v_i))^2-\sum_i|\gamma v_i|^2
                       \le 2l M^{3/2}-|\gamma|^2 M^2 .
$$
But $|S_2|\le C(1+D_0 M^{7/4})$ at radius $r$. In the disk this follows by the Schwarz integral for the imaginary part, whose kernel costs at most $(r_2+r)/(r_2-r)$, with the real constant at the center fixed. In the exterior first split off the negative powers of the Laurent series, bounded beyond $r_1$. The remaining entire function has the same bound for its imaginary part on the circle $r_2$ up to an additive constant. This proves (4) because $D_0\le M^{1/10}+H^2$. We can reduce the constant in (4) by half and perturb the point to miss all discrete exclusions on its radial access. In the exterior the chosen radii tend to infinity by boundedness on compact annuli.

**Access to this root.** We recall the path count to specify its application to a finite list with many large roots. On the initial circle in the exterior case we can pass to a subsequence of angles tending to one angle, using a fixed ordinary initial circle. On the disk the initial point is zero. Choose parallel cuts from the finite deleted points in the $v$ plane to infinity, with distinct perpendicular projections, choosing the direction $e^{i\psi}$ to avoid all initial pair alignments at the limiting start. For a cut from $b$ and the chosen radial angle $\theta$, count zeros of
$$
   \prod_{i,j}\left(v_i(e^{i\theta}\xi)-b-
            e^{2i\psi}\overline{(v_j(e^{i\theta}\bar\xi)-b)}\right).
$$
This is holomorphic by separate symmetry and bounded above in log modulus by $C(1+H)$ up to $r'$. Each meeting with a cut on the real $\xi$ segment contributes a zero. The product is uniformly away from zero at the initial point. On the disk Jensen's formula now bounds the count up to $r_2$ by $C(1+H)D_0$. On the exterior use annular Jensen as in (9)–(10) of the [preceding proof](rational-exteriors-and-disconnected-singularities.md). The inner mean and a lower slope bound are uniform by local convergence of the products to a nonzero holomorphic product. The resulting bound is $C(1+H+\log r)D_0$ since $\log(r'/r_2)\ge c/D_0$.

As in that proof, the slit domain is simply connected and each crossing costs a bounded compact connector. Each initial root at the fixed base can be prepared by one of finitely many paths with an accompanying second determination. Thus $L\le C(1+H)D_0$ in (1), since $\log r=o(H)$ in the exterior case. The second parameter in the exterior has a fractional-power expansion at infinity, so $S\le C(1+r)^C=e^{o(H)}$. On the disk $S$ is bounded. Now $X=f(v_i)=a v_i+O(1)$ at the chosen large root. Its modulus is $O(M)$ and $|\Re(\alpha X)|\ge c M^{3/4}$, contradicting (1). This proves both estimates.

## 3. A totally disconnected deleted set

Work first on a small disk on which $W$ and all the needed second parameter branches are ordinary and the corresponding values stay in regular charts. We prove meromorphic extension of the list polynomial through a relatively closed totally disconnected set by induction on its degree. The empty list needs no proof. As before fill every point admitting meromorphic extension of the coefficients and write $K$ for the remaining relatively closed set. Existing zero identities on a branch continue along the enlarged domain off the discrete exceptions, by the trace formula, even if the paths of previous access and of new access differ. Each nonconstant branch has at least one such access. To see this one can start at ordinary points of the original domain, which is dense, then lift short paths to new ordinary points. This argument also applies after factoring a list locally.

**Removing one group of roots.** Suppose that along a sequence tending to $s\in K$ one root tends to an ordinary finite value $v_*$ on a fixed local determination of both field coordinates. We exclude from ordinary values the finite deleted and critical values in the inverse charts. Apply Weierstrass preparation to the nonzero equation $U(f(v),W(q))=0$ near $(v_*,s)$, removing a common power of $q-s$ if necessary. Its prepared polynomial in $v-v_*$ has bounded roots and, after deletion of repetitions, simple branches on a small punctured disk. For points of the sequence sufficiently near $s$ one of these germs agrees with a root of $Q$, by the continued identity. Choose such an ordinary starting point.

Take its full orbit around the puncture within the prepared polynomial. All these branches occur among the roots of $Q$ on the smaller disk off $K$. Indeed a loop of winding one can be drawn there avoiding discrete exceptions and connected to the starting point. Such contours follow by isolating a small relatively open and closed piece of $K$ about $s$ and surrounding it by a fine polygonal enclosure, as in [Section 2 of the preceding proof](rational-exteriors-and-disconnected-singularities.md). The loop generates the fundamental group of the disk punctured only at $s$ for the prepared branches. Agreement of the germs persists by continuation. Their monic product has bounded single-valued coefficients through the puncture by removability. It divides $Q$ off $K$ by the identity theorem. The quotient still has the required reached zero identities, hence extends near $s$ by the induction hypothesis. This contradicts $s\in K$.

**When no root has such an approach.** Enclose a proposed residual point in a small Jordan region $V$ with boundary disjoint from $K$ and from all discrete exceptions. Then every root over $V\setminus K$ is bounded. Otherwise start with a large root beyond all boundary values and lift a path of $v$ values to infinity on a growing ray. Stay outside all boundary values and avoid the countably many critical values of the projection to $v$ on the root surface, and values over the discrete exceptions. All branches are nonconstant. A stop before infinity cannot occur. A compact cluster over $V\setminus K$ allows further lifting by local inversion. A cluster over $K$ gives exactly the forbidden approach on a fixed determination, since $v$ follows one path to an ordinary endpoint and the second branch stays on its fixed regular disk. The whole ray contradicts (1).

For completeness, take the universal disk cover of $V\setminus K$. The covering coordinate and the polynomial coefficients are bounded holomorphic functions there, so they have radial limits almost everywhere. Interior limits of the covering coordinate are impossible by an evenly covered chart. At a radial limit in $K$ the limiting polynomial can have only exceptional roots by the preceding argument. Indeed ordinary roots can be followed to their limits by disjoint root neighborhoods and avoidance of the countably many radii hitting discrete exceptions. Their tails give fixed determinations. There are finitely many monic polynomials of this degree with all roots exceptional. Positive boundary measure of such limits would force constant coefficients by boundary uniqueness, which is impossible. Thus almost every radial limit of the covering coordinate lies on $\partial V$.

The Poisson bound on the cover gives the maximum principle on $V\setminus K$ using just $\partial V$ for bounded holomorphic functions continuous up to that boundary. For each coefficient subtract the interior Cauchy integral of its boundary values, and extend the difference to the outside by the negative exterior Cauchy integral. The result is bounded, holomorphic across $\partial V$ and zero at infinity. Its maximum must be on $\partial V$ by the two maximum principles, so it vanishes identically. Thus every coefficient extends, a contradiction. This proves the induction.

On the compact parameter surface only finitely many points of the deleted set for $Z$ can now remain, since the finite-valued second coordinate is meromorphic near it. At each such point use a local coordinate tending to infinity. Section 2, first estimate, finishes the extension. Interchange $Z,W$ to extend the corresponding list for $u$. Both original coordinate germs are now algebraic over the meromorphic function field of the compact surface. That field has transcendence degree one, for example by the monomial count in the preceding proof. Thus $Z,W$ are algebraically dependent. The [one-wave algebraic arc argument](one-wave-rational-exteriors-and-algebraic-arcs.md) proves the arc assertion and Theorem 1.

## 4. A Jordan edge

Suppose $W$ extends regularly through an open Jordan edge on one side of which the list is given, with $W$ in a regular inverse chart after shrinking. We show that $Q$ extends holomorphically across a dense open part of that edge. Again use induction on the list size. If an open subarc admits no such extension at any point, restrict to a small Jordan patch along it, parametrized homeomorphically up to the edge by the closed disk and conformally inside. Denote the disk variable by $w$. The coefficients of $Q$ in this disk are holomorphic and (2) holds.

As in Section 3, no root can converge to an ordinary finite value on a fixed determination along a sequence tending to this open edge. Indeed Weierstrass preparation in the original parameter coordinate gives a finite group of local branches with a possible branch point at the limit. Use a sufficiently small connected one-sided neighborhood, for example the image of a disk cap, on which the branches are holomorphic after a choice of each determination. Its interior is simply connected and misses the possible branch point. A branch agreeing with a root on a germ continues to divide the list polynomial throughout this neighborhood. It extends across a neighboring smaller open edge interval by ordinary local inversion of the prepared polynomial away from the limit. Remove this factor and use induction on the quotient along that smaller interval. If the quotient has degree zero the first factor already suffices. In either case we have the forbidden extension.

We give a length and area argument to show the roots bounded near each closed subarc. This avoids any lower bound for their product.

Suppose some root becomes arbitrarily large along $w_i$ converging to an interior point of the disk arc. Take a fixed sector
$$
                r_0<|w|<1,\qquad \theta_1<\arg w<\theta_2
$$
with the entire outer arc in the proposed barrier and the limit strictly between its ends. Choose a smaller central sector about the limit separated from the sides and the bottom by a fixed Euclidean distance $d_0>0$. Use the root surface above the larger sector, omitting discrete exceptional points, and define for ordinary target values $v$
$$
    D(v)=\sum_{\text{inverse points above }v}
                                |dw/dv|^2 .
$$
Each term uses a local inverse on the root surface. The sum counts all inverse points in this sector. Off the countable exceptional values these can be computed in a countable atlas of regular charts. By change of variables, for sufficiently large $R$ and some $\sigma>0$,
$$
      \int_{|v|\ge R} D(v)\,d{\rm area}(v)
        \le l\,{\rm area}\{w:1-|w|\le C R^{-\sigma}\}
        \le C_1 R^{-\sigma}.                                               \tag{7}
$$
Indeed (2) puts every such point in that collar. Over any parameter point there are at most $l$ roots. One may partition regular charts into disjoint measurable pieces for the integral. The discrete omitted and critical points have area zero.

On this surface any inverse path staying at large $|v|$ and avoiding the countable exceptional values continues up to a side of the sector, or until the end of the specified target path. A stop at a finite ordinary target before reaching a side would either allow local inversion or give a forbidden fixed-determination cluster on the outer edge. This also rules out a stop at either outer corner. The second variable stays on its regular disk. These observations apply to every compact prefix, including to paths with many different lifts.

For arbitrarily large $R$, every radius $\rho$ between $R$ and $2R$ occurs for some root within the central sector. To see this, connect a point carrying a root larger than $2R$ to a fixed interior point there, continuing the chosen root and avoiding discrete exceptions. The endpoint roots at the fixed point are bounded. From (7) and polar coordinates we may choose one such radius $\rho$ avoiding all exceptional moduli, with
$$
                    \rho^2\int_0^{2\pi} D(\rho e^{i\theta})\,d\theta
                              \le C_2 R^{-\sigma}.
$$
Lift the circle starting at the indicated central point. Its projected length in the $w$ plane for any partial turn of at most $2\pi$ is bounded by
$$
             \rho\int_0^{2\pi}\sqrt{D(\rho e^{i\theta})}\,d\theta
                           \le C_3 R^{-\sigma/2}.
$$
For large $R$ this is less than $d_0/3$. Thus the lift reaches every angle without leaving the sector. We need no return to the initial sheet.

Choose a fixed open interval $I_+$ where $\Re(\alpha a e^{i\theta})\ge c>0$. On each radial range $r\le s\le2r$, Cauchy–Schwarz with weights $s$ and $1/s$ gives
$$
 \int_{I_+}\int_r^{2r}\sqrt{D(s e^{i\theta})}\,ds\,d\theta
 \le (|I_+|\log 2)^{1/2}
         \left(\int_{|v|\ge r}D(v)\,d{\rm area}(v)\right)^{1/2}.
$$
Sum from $r=\rho$ over successive doublings. The right sides sum to $O(R^{-\sigma/2})$. Hence there is a ray of $I_+$ avoiding all exceptional values on which the total length bound from $\rho$ to infinity is less than $d_0/3$. From the reached point on the circle its lift cannot meet a side. Along the lifted ray the first physical coordinate is $f(v)=av+O(1)$ and the second stays in a fixed regular disk with one determination. This contradicts (1). The desired uniform bound follows.

With the roots bounded, restrict to a smaller Jordan patch along an open subarc and take radial limits of the coefficients after disk parametrization. Almost everywhere the limiting polynomial can have only exceptional roots, by the fixed-determination argument. Boundary uniqueness again makes all coefficients constant, a contradiction. This proves the asserted continuation on a dense open subset.

For Theorem 2, the continuations of $P$ on the annulus exhaust its minimal polynomial. Indeed an orbit of roots would otherwise give a proper monic factor with meromorphic coefficients by the isolated pole growth bound. They all arise from the list under $f$, ignoring repetitions. Wherever $Q$ continues, the coefficients of the monic polynomial of $f(v_i)$ are meromorphic symmetric expressions in its roots. Remove any repetitions by the polynomial greatest common divisor with its derivative over the local meromorphic field. This gives the continuation of the minimal polynomial of $P$ there, with at most isolated poles. Dropping the isolated poles yields the claimed dense open set.

**What worked.** A sum of squares of the large arguments detects an incident direction of growth even if the product of the inverse values stays small. Factoring out a regular group of branches permits induction without any common choice of sheet. At an edge the collar area bound controls the lengths of both a full turn and a ray to infinity.

**Where this stops.** There is no bound here on the number of values of an arbitrary continued zero curve. A wall for which the number of values is infinite can evade the list estimates. Also the conclusions at an edge allow further branching away from the initial domain.

[Checks](check_finite_branching.py) test the example, cancellation in the power sums, the choice of exponents and the area estimate on explicit multiple covers.
