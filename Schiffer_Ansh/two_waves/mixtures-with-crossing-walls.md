# Finitely many matches over all mixtures, allowing crossing walls

Fix a sound-soft obstacle $D$ in $\mathbb R^n$, $n\ge2$, a wavenumber $k>0$ and two distinct unit directions $d_1,d_2$, possibly opposite. The obstacles are nonempty bounded open solids with $C^2$ boundaries and connected exteriors. The number of components may vary. Put
$$
      P(x)=e^{ikd_1\cdot x},\qquad Q(x)=e^{ikd_2\cdot x}.
$$
Write $F_H(I)$ for the full complex far field for obstacle $H$ with incident field $I$, and $E_H=\mathbb R^n\setminus\overline H$.

**Theorem.** Let $\mathcal C$ be a family of competitors such that for every **three distinct** members $H_i,H_j,H_l$,
$$
                      E_{H_i}\cap E_{H_j}\cap E_{H_l}
                        \quad\text{is connected}.
\tag{1}
$$
Then the set below is finite.
$$
 \{H\in\mathcal C:F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
                   \text{ for some }(\alpha,\beta)\ne(0,0)\}.
\tag{2}
$$
In particular this holds for solids star-shaped about a common point. Indeed from any common fluid point the ray going away from the center stays in the common fluid. No condition in (1) involves the reference obstacle unless it too is included in the family.

**Corollary.** The set (2) is finite for the family of **all convex competitors** in any dimension, with no restriction on $D$ beyond admissibility. In particular the convex competitors matching a single mixture are exactly those matching both prescribed waves, except at finitely many ratios $[\alpha:\beta]$. Each extra obstacle can occur at only one ratio by linearity.

Crossings, tangencies, arbitrarily small components and loss of smoothness in a limiting sequence are allowed under (1). This extends the [result without crossing component walls](all-mixtures-without-crossing-walls.md) since in that setting the maximal components in a finite union have disjoint closures and connected exterior together. The proof below takes no limit of the shapes. It bounds the energy of differences of the **fields extended by zero**, even though there need not be a regular limiting wall on which to integrate.

## 1. Relations in the common fluid

Suppose (2) is infinite. By [the fixed-mixture finite list and the uniform enclosure](one-equal-amplitude-measurement.md) there is a sequence of distinct competitors matching at distinct ratios, all contained with $D$ strictly inside one ball $B$. After passing to a convergent subsequence of ratios, interchanging $P,Q$ if necessary and normalizing, write the inputs as
$$
    I_0+t_i Q,\qquad I_0=P+z_* Q,\qquad
    0\ne t_i\to0,\qquad t_i/|t_i|\to\tau,\quad|\tau|=1.
\tag{3}
$$
Discard initial terms so the arguments of $t_i/\tau$ have absolute value less than $\pi/12$. Denote the total fields of $D$ at $I_0,Q$ by $f,g$. Let $u_i$ be the total field of $H_i$ for its input in (3), extended by zero in the closed solid. On a common outer collar of $B$, Rellich's lemma gives
$$
                            u_i=f+t_i g.
\tag{4}
$$
The $u_i$ are continuous and in $H^1(B)$. Write $E_i=E_{H_i}$.

Let $O$ be the open set of points belonging to at least two $E_i$. On $E_i\cap E_j$, $i\ne j$, form the analytic functions
$$
             b=(u_i-u_j)/(t_i-t_j),\qquad a=u_i-t_i b.
\tag{5}
$$
At points also in $E_l$ we have $u_l=a+t_l b$ by (1), (4) and unique continuation. Consequently (5) is independent of the chosen pair on overlaps, and
$$
             u_i=a+t_i b\quad\text{on }O\cap E_i .
\tag{6}
$$
A component of $E_i\cap E_j$ meeting any third exterior connects to the outer region by (1). On it $a,b$ are continuations of $f,g$. A component meeting no third exterior supports at most those two fields and requires no continuation from infinity.

In particular $\sup_i |u_i(x)|<\infty$ at each fixed $x$, by (6) on $O$ and since at most one value is nonzero elsewhere. This is a pointwise assertion with no uniform bound in $x$.

On $H^1(B)$ put
$$
  q(v,w)=\int_B(\nabla v\cdot\nabla\bar w-k^2 v\bar w),\qquad
  A(v,w)=\int_{\partial B}\partial_r v\,\bar w,\qquad
  J(v,w)=q(v,w)-A(v,w).
\tag{7}
$$
We use $A,J$ only for functions whose outer collar values lie in the span of $f,g$. There $A$ is Hermitian by Green's formula for the **one reference** $D$, where both fields vanish on its wall. For each $i$, $J(u_i,u_i)=0$ by Green's formula for $H_i$.

We will twice use this observation. A pointwise almost everywhere bounded sequence in $H^1(B)$ with $q(v_i,v_i)$ bounded above is bounded in $H^1(B)$. Otherwise normalize a subsequence by its diverging norms. By compactness a further subsequence converges in $L^2$ and almost everywhere, necessarily to zero. Its squared gradient norms then tend to one, contradicting the upper bound after normalization.

Apply this to $u_i$ using (4), (7). Pass to a subsequence converging weakly in $H^1$, strongly in $L^2$ and almost everywhere to $u$. Its collar value is $f$. In what follows $O,a,b$ can be retained from the original sequence. By (6), almost everywhere in $O$ the limit equals either $a$ or zero, and it is zero off $O$.

## 2. Where the limit solves the equation

Fix a retained $i$ and let $U_i=\{x\in B:u_i(x)\ne0\}$. On $O\cap U_i$ we claim that $u$ is locally either $a$ or identically zero, as an almost everywhere equality. In particular $u$ solves Helmholtz there.

Take an open box with closure in $U_i\cap E_j$ for some $j\ne i$. If the component of $E_i\cap E_j$ has no third exterior, the claim holds. Otherwise in a neighborhood of the closed box the analytic function
$$
   G=\big|(b\nabla a-a\nabla b)\wedge
                  \overline{(b\nabla a-a\nabla b)}\big|^2
\tag{8}
$$
is not identically zero by [the rank calculation for the two total fields](one-equal-amplitude-measurement.md#1-the-quotient-of-the-two-total-fields-has-real-rank-two-somewhere). Indeed $a,b$ continue the independent pair $f,g$ from the outer region. The wedge denotes the list of two-row minors. On every wall $\partial H_m$ within the box, $m\ne i,j$, (6) and continuity give $a+t_m b=0$. Differentiating along the wall shows that (8) vanishes there. At any point of the box at most one such wall can occur, since otherwise $a=b=0$ and $u_i=0$.

Almost every straight segment across the box parallel to any given coordinate axis has only finitely many zeros of $G$. Indeed its restriction is analytic past the endpoints, and the lines on which it vanishes identically have transverse measure zero by the zero-set property of a nontrivial real analytic function and Fubini's theorem. Thus on almost every such segment all sufficiently late obstacles have **no wall**. On that segment $u_m$ is either everywhere zero or everywhere $a+t_m b$ for each sufficiently late $m$. Since $a$ is nontrivial by continuation, $a\ne0$ almost everywhere in the box. The almost everywhere convergent subsequence therefore gives $u/a$ constant almost everywhere on almost every segment, with value zero or one. Applying this to every coordinate shows that $u/a$ is constant almost everywhere in the box, for example by taking its distributional derivatives. This proves the claim. The almost everywhere statements concern only spatial integration. The directions are prescribed.

We will also need the zero boundary property on the possibly irregular set $O\cap U_i$. For every smooth cutoff $\chi$ compactly supported in $U_i$,
$$
                         \chi u\in H^1_0(O\cap U_i).
\tag{9}
$$
Indeed for $m\ne i$ the function $\chi u_m$ lies in $H^1_0(E_m\cap U_i)$ since $u_m$ vanishes on its smooth wall. This follows by local zero-trace approximation and multiplication by a cutoff in $U_i$. The set $E_m\cap U_i$ lies in $O\cap U_i$. Pass to the weak limit in this closed linear subspace.

## 3. A sign without a normal derivative at the limit

We prove that
$$
                  \Re J(u,e^{i\theta}u_i)\ge0
                        \qquad (|\theta|\le\pi/6).
\tag{10}
$$
The interval of angles will control the imaginary part too.

Take a small open ball $V$ with closure in $U_i$ and a complex constant $c$ such that
$$
                 \Re(\bar c\,\tau u_i/t_i)>0
                          \quad\text{on }\overline V .
\tag{11}
$$
Set $w=\Re(\bar c u)$. It solves Helmholtz on $O\cap V$, is zero almost everywhere in $V\setminus O$, and has the local zero boundary property (9). For every sufficiently late $j\ne i$, at points of $\partial H_j\cap V\cap O$ where $u=a$ locally we have
$$
             a=-\frac{t_j}{t_i-t_j}u_i,\qquad
                       \Re(\bar c a)<0.
\tag{12}
$$
Indeed $a+t_j b=0$ on such a wall by continuation on the local fluid side and (6). The sign follows uniformly from (3), (11) and compactness.

Consider any connected component $C$ of $\{w>0\}$ **within** $O\cap V$, using the analytic representative there. On $C$ we have $u=a$ by Section 2. By (12) no sufficiently late wall meets $C$. Since $u_m\to u$ almost everywhere and $u$ is nonzero on $C$, all sufficiently late $E_m$ contain $C$. Choose two distinct such indices $j,l$ different from $i$. Then
$$
                         \overline C\cap V\subset O.
\tag{13}
$$
Otherwise at a point in $V\setminus O$ the fields $u_j,u_l$ both vanish because $u_i\ne0$. But on $C$, (5)–(6) express $u_i$ as a fixed linear combination of $u_j,u_l$. Continuity gives a contradiction at that point. The indices in this argument can depend on $C$.

Here are details of the distributional sign implied by (13). For $w_+=\max(w,0)$ and $w_-=\max(-w,0)$, both distributions
$$
                    \mu_\pm=(\Delta+k^2)w_\pm
$$
are positive measures on $V$. For the positive part, test the equation for $w$ in $O\cap V$ against $\phi\min(w_+/\epsilon,1)$ with $\phi\ge0$ smooth and supported compactly in $V$. This is allowed by (9) and Sobolev truncation. After moving the differentiated truncation to the other side, the pairing defining the measure is the limit of
$$
           \frac1\epsilon\int_{\{0<w<\epsilon\}\cap O\cap V}
                                      \phi|\nabla w|^2\ge0 .
$$
Apply the same argument to $-w$. The two measures agree in $O\cap V$ by the equation there.

In addition $\mu_+$ gives no mass to $V\setminus O$. To see this, use each positive component $C$ separately. The function $w_+1_C$ belongs locally to $H^1(V)$ with gradient $1_C\nabla w$. Indeed on compact subsets of $V$ truncate first at a positive height on $C$ and extend by zero. This has no jump since (13) keeps the closure inside the region of continuity and $w$ is zero on the relative boundary of $C$. Let the height decrease to zero. The same test as above restricted to $C$ gives a positive measure for this function, supported in $\overline C\cap V$, hence in $O$. The sum of the functions converges locally in $H^1$ to $w_+$ by disjointness, with only countably many components. Thus $\mu_+$ is the sum of their positive measures, proving the assertion even for components accumulating at the boundary of $O$.

It follows that $-(\Delta+k^2)w=\mu_--\mu_+$ is nonnegative in $V$. Equivalently,
$$
                \Re q(u,c\phi)\ge0
              \quad (0\le\phi\in C^\infty_c(V)).
\tag{14}
$$
To pass to (10), take a smooth nonnegative cutoff equal to one on a smaller ball containing all obstacles and zero near $\partial B$. In $J(u,e^{i\theta}u_i)$ only $q$ against the cutoff times $e^{i\theta}u_i$ remains, by integration in the outer collar. Truncate this test away from $|u_i|=0$ by a smooth factor equal to zero for $|u_i|\le\epsilon$ and one for $|u_i|\ge2\epsilon$, with derivative bounded by a constant times $1/\epsilon$. The tests converge in $H^1$ since the differentiated factor multiplied by $u_i$ is bounded by a constant times $|\nabla u_i|$ on the shrinking transition set.

On the remaining compact support the value $e^{i\theta}u_i$ lies strictly in the half-plane (11) for $c$ by (3). Locally it is a nonnegative smooth linear combination of two constant vectors strictly in that half-plane throughout a small ball, by taking their arguments just to either side of its central argument. A finite nonnegative partition of unity and (14) prove the required inequality. Passing to the limit proves (10).

## 4. From the sign to exact equality

Taking the weak limit in (10) at $\theta=0$ gives $J(u,u)\ge0$. Lower semicontinuity using strong $L^2$ convergence and (4) gives $J(u,u)\le0$. Hence
$$
                  J(u,u)=0,\qquad v_i=(u_i-u)/t_i,\qquad
      |t_i|^2 J(v_i,v_i)=-2\Re J(u,u_i)\le0 .
\tag{15}
$$
All $v_i$ equal $g$ on the outer collar.

For use with these quotients, define a measurable set $M$ of points in $O\cap B$ where $a\ne0$ and $u=a$. In each component of $O$ reached by three exteriors $a$ has zero set of measure zero by continuation. On any other component the pair of indices is locally constant and hence constant, since a point in a third exterior would give a path to infinity. Consequently, up to null sets, on $M$ every sufficiently late field at the point is $a+t_i b$, and off $M$ every sufficiently late field at the point is zero. Here the index can depend on the point. This follows directly from (6) and the almost everywhere convergence to $u$. In particular $v_i$ is pointwise almost everywhere bounded and converges to
$$
                          v=b\,1_M
$$
with the convention of zero outside $O$. The compactness observation of Section 1 and (15) give, on a further subsequence, weak $H^1$ and strong $L^2$ convergence to $v$, with $J(v,v)\le0$.

Since $J(v_i,v_i)$ is now bounded, (15) gives $\Re J(u,u_i)=O(|t_i|^2)$. Using both signs of $\theta=\pi/6$ in (10) implies $|\Im J(u,u_i)|\le\sqrt3\Re J(u,u_i)$. Hence
$$
          J(u,v)=\lim_i J(u,v_i)=0,\qquad
          y_i=u+t_i v,\qquad J(y_i,y_i)\le0 .
\tag{16}
$$
This step allows ratios approaching their limit along a curved path in the complex plane.

Almost everywhere the two values $x=u_i$ and $y=y_i$ satisfy
$$
               x=0\quad\text{or}\quad y=0\quad\text{or}\quad x=y .
\tag{17}
$$
Indeed off $M$ we have $y=0$, and on $M$ use (6) whenever $x\ne0$. The set where $x\ne y$ has measure tending to zero by the eventual equalities at each point. On the outer collar $x=y$ for all $i$.

We give the last energy argument because weak convergence alone would not imply exact matching. Let $z_i=x$ on $\{y=0\}$ and zero elsewhere. By (17) it is a Lipschitz function of the pair $(x,y)$, for example
$$
              z_i=x\max(1-2|y|/|x|,0)
$$
with value zero at $x=0$. The formula is Lipschitz by the bounded derivatives on the two pieces away from $x=0$ and continuity there. Thus $z_i\in H^1_0(B)$ and it vanishes in $H_i$. In particular it is a valid zero-boundary test on $B\cap E_i$, by smoothness of the individual wall. Sobolev gradients agree almost everywhere on equality sets, so
$$
                         q(z_i,z_i)=q(u_i,z_i)=0 .
$$
For all sufficiently large $i$ this forces $z_i=0$. Indeed any nonzero $H^1_0(B)$ function supported on a set of sufficiently small volume has strictly positive $q$, by [the Fourier volume estimate](one-equal-amplitude-measurement.md#2-why-the-exceptional-set-is-countable). This applies to complex functions as well.

Now $y_i-u_i$ is nonzero only where $u_i=0$. By the same gradient locality and equality of collar data,
$$
       q(y_i-u_i,y_i-u_i)=q(y_i,y_i)-q(u_i,u_i)=J(y_i,y_i)\le0 .
$$
The volume estimate again gives $y_i=u_i$ for all sufficiently large retained indices. Thus these fields are exactly $u+t_i v$ **on the whole ball**, with zero extensions included.

Each physical field is nonzero almost everywhere in its connected fluid by analyticity and its incident term. Its nonzero set therefore agrees almost everywhere with $B\setminus\overline H_i$. On $M$ the expression $a+t_i b$ can vanish identically on no open component reached by three exteriors, by continuation to $f+t_i g$. Its zero set there has measure zero. Off $M$ the fields vanish. Thus every sufficiently late $H_i$ agrees with every other one up to a null set. Regular open solids with smooth walls that agree almost everywhere are identical. This contradicts the distinct choices and proves the theorem.

## 5. Convex competitors

If $n\ge3$, the exterior of the union of any three compact convex solids is connected. From a point outside them, choose for each solid a strictly separating linear functional pointing away from it. There is a nonzero vector on which all three functionals are nonnegative. Take a vector orthogonal to the first two normals and choose its sign using the third. The ray in that direction stays outside all three solids and reaches the exterior of a ball. This proves (1).

Let $n=2$ and suppose that infinitely many convex competitors work. Select a sequence satisfying (3)–(4), using only the uniform enclosure and fixed-mixture finite list. If infinitely many closed competitors contain a common point, those members satisfy (1) by convexity, which is impossible. Thus every point lies in at most finitely many of the closed competitors.

Pass to a Hausdorff convergent subsequence of the closed convex sets with nonempty compact convex limit $K$. For example take a uniformly convergent subsequence of their distance functions on the closed enclosing ball. Compactness identifies the zero set with the Hausdorff limit. The limit has empty interior, since a triangle of positive area in $K$ could be approximated by triangles in the competitors, whose interiors would eventually contain its centroid. There are two cases.

**One point.** Write $K=\{p\}$. Fix two early indices $i,j$ missing $p$ with their closures. The exterior of two convex solids in the plane is connected by the same ray argument, now taking a vector perpendicular to just the first normal. Thus (5) continues $f,g$ from infinity to a disk about $p$ disjoint from those two solids. Take a smaller concentric disk. For late $m$, $\overline H_m$ is inside the smaller disk, and $u_m=a+t_m b$ on the remainder of the larger disk outside $\overline H_m$. Indeed an access from infinity in $E_i\cap E_j$ reaches the outer annular part without entering the smaller disk, by stopping at its first approach. The disk minus the smaller convex solid $\overline H_m$ is connected. Continuation from the access gives the identity. Hence $a+t_m b$ is a nontrivial Dirichlet solution throughout $H_m$, impossible as its area tends to zero.

**A segment of positive length.** Put the segment on a horizontal line, with a relative interior point at $(0,0)$. For every horizontal coordinate $s$ in a fixed smaller interval about zero, all sufficiently late convex solids meet the vertical line through $s$, since their projections converge to the whole segment. Their vertical coordinates tend uniformly to zero. Infinitely many of the closed solids meet the vertical line at zero strictly on the same side of $(0,0)$, since each section is an interval and the point belongs to only finitely many solids. Reverse the vertical coordinate if needed so that side is above zero.

Choose two such indices $i,j$. By compactness there exist $\delta,\eta>0$ such that the entire half-strip $|s|<\delta,\ y<\eta$ is free of both closed solids. Take $\delta$ small enough that the horizontal interval is strictly within the limiting projection. The functions (5) are analytic in this strip and continue $f,g$ from below. For large $m$ and each $|s|<\delta$, let $y_m(s)$ be the lowest point of the closed vertical section of $\overline H_m$. It lies below $\eta$ and tends to zero. The vertical access from below shows $u_m=a+t_m b$ up to this point from the fluid. It holds on the local exterior side of a whole wall patch there by connectedness of that side, so (8) vanishes at $(s,y_m(s))$.

For every fixed $s$, only finitely many $y_m(s)$ can be zero since $(s,0)$ belongs to at most finitely many closed solids. Thus the zeros on this line include infinitely many distinct heights tending to zero. Analyticity gives $G=0$ along the line in the strip. Varying $s$ contradicts the rank calculation (8), completing the proof of the corollary.

**Checks and limits.** The [algebra checks](check_crossing_mixtures.py) test the phase signs in (10)–(16), the extraction in (17) and the separating directions used in the convex case. The compactness and distribution arguments above carry the proof. The decisive step is (13). It prevents a positive part of the limiting field from contributing a boundary measure of the wrong sign. When a third exterior cuts off a common bounded pocket, (6) need not hold in the pocket. The argument also permits isolated competitors matching both prescribed waves. Such a competitor belongs to (2) for every ratio, so finiteness of (2) alone cannot prove two-wave uniqueness.
