# Nested walls with a logarithmic modulus at the outer edge

Let $K,W$ be planar Jordan domains with $\overline K\subset W$. Compare the two sound-soft obstacles $A\cup K$ and $A\cup W$, with $C^2$ walls and connected exteriors. The common part $A$ can be empty or consist of finitely many components separated from $\overline W$. Let $F$ map $a<|t|<1$ conformally onto the gap, taking the inner rim to $\partial K$. Assume $F$ is holomorphic and injective on a neighborhood of the closed physical annulus and continues holomorphically to $\rho<|t|<1/\rho$ with $0<\rho<a$.

**Theorem.** Suppose the modulus of continuity of $F$ in a collar just inside $|t|=1/\rho$ satisfies
$$
      \omega_F(h):=\sup_{|t-t'|\le h}|F(t)-F(t')|
                        =o(1/\log(1/h))\quad(h\downarrow0).        \tag{1}
$$
There is no growth assumption at $|t|=\rho$. If the full complex far fields agree for one prescribed incident plane wave at $k>0$, then $F$ continues holomorphically through **both** arcs
$$
        \rho e^{i\theta},\quad \rho^{-1}e^{i\theta}
                    \qquad(\theta\in I)
$$
for some nonempty open interval $I$. In particular if either circle is a natural boundary, the obstacles are distinguishable at every prescribed pair of distinct directions, already by either one of them.

This includes every Dini modulus, since integration over $[h,\sqrt h]$ bounds $\omega_F(h)\log(1/h)/2$ by a vanishing tail of the Dini integral. It also includes some non-Dini moduli. The [previous estimate](simultaneous-edges-with-infinite-area.md) required a bound $C\exp(-c(\log(1/h))^\beta)$ with $\beta>1/2$. As before the question concerns an individual pair at an individual frequency. No varying directions or approaching sequence of obstacles is used.

The new point is that the four paths in the continuation proof need only be followed **up to an error tending to zero in the scaled coordinate**. We allow detours and estimate their effect on the other coordinate by a weighted Dirichlet integral. A small positive term in the metric treats critical points without inverse branches.

## 1. The required paths

We give the inputs from the [proof with unrestricted inner growth](simultaneous-edges-without-an-inner-bound.md), called the edge proof below. Put
$$
    B=-\log\rho,\qquad l=-\log a,\qquad H(w)=F(e^w),\qquad
    X(w)=H(w),\quad Y(w)=\overline{H(-\bar w)},\quad Z(w)=H(w-2l).
$$
The edge of interest is $\Re w=B$. The first coordinate $X$ is continuous there by (1), the other $Y$ may be unbounded, and $Z$ is holomorphic across the edge. Suppose the measured patterns agree and paired continuation fails. Sections 1–2 of the edge proof, using only continuity of $X$, give an interval on this edge with the following properties.

* The values of $X$ are in an accessible disk in the physical exterior of $A\cup W$. The values of $Z$ are in a disjoint disk, with $Z'\ne0$. The same continued solution has zeros at $X(w)$ and at the regular parameter $w-2l$ projecting to $Z(w)$, on a fixed chain of horizontal charts.
* No rectifiable path from inside approaching the open interval has finite variation in $Y$. It is enough to use paths piecewise smooth on compact initial portions. The finite variation argument gives simultaneous continuation through some arcs if such a path exists.

Choose two nearby edge points there, with all four endpoint values distinct, as in Section 3 of the edge proof. We need large scales $M$ common to the two points. At each point take a fixed finite collection of polygonal paths from zero, with any required common initial segments. Equivalently take a finite rooted tree of straight steps in the complex plane, each traversed in time one with a specified velocity $v$. A turn or a split is a vertex. Rotations of the collection are allowed. The following properties suffice.

1. The common start has an approach of bounded parameter length and $o(M)$ variation of $Y$, with the earlier compact part of the approach fixed up to bounded changes.
2. With $y=Y/M$, each step has a parameter path $w(s)$ such that
$$
         \int_0^1 |(y(w(s)))'-v|\,ds=o(1).                       \tag{2}
$$
   The steps start at the preceding endpoints and shared steps are identical. Total parameter length during the steps tends to zero. All starts and steps approach the chosen edge point.
3. On each tree either the total variation of $X$ along its steps is $o(1)$, or $X$ stays within $o(M^{-1/2})$ of its value at the start.

We check the use of (2) in Section 5. We first prove the path assertions. All small quantities below concern fixed patches, a fixed tree and fixed $C_0>1$, with $M=C_0T$ and $T\to\infty$. We can then shrink the patches and increase $C_0$ by a diagonal choice.

## 2. The size of a reachable set

Use the reachability construction of [Sections 2–3 of the previous estimate](simultaneous-edges-with-infinite-area.md). In each patch fix an interior base point at depth $d_0$ with an inside half-neighborhood of radius $5d_0$ available. For $2d_0\le r\le4d_0$ let $E_T(r)$ be reachable from the base by paths of parameter length less than $r$ and $Y$ variation less than $T$. These are separate bounds. Define
$$
 G_T(r)=T^{-2}\int_{E_T(r)}|Y'|^2\,dA,\qquad L_T(r)=\log G_T(r).
$$
For every finite $T$ these open sets have compact closure in the patch away from the edge. Otherwise paths parametrized by arclength have a uniformly convergent subsequence up to first edge contact. On every compact initial part the limit has $Y$ variation bounded by $T$ by finite partitions. Polygonal approximation on successive compact portions with summable extra variation gives the forbidden approach. The other three sides remain away by construction.

Also $L_T(2d_0)\to\infty$. From the base take short vertical displacements up to $d_0/4$, then horizontal segments toward the edge up to $Y$ variation $T/2$ after the displacement. Each segment must reach that variation. On its portion within any fixed small distance $h$ of the edge the variation is at least $T/2-C_h$, with $C_h$ uniform in height. Integrating the Cauchy–Schwarz lower bound $(T/2-C_h)^2/h$ for the squared derivative over heights, then sending $h$ to zero, proves the assertion.

Write $m$ for the maximum number of steps in any root-to-leaf path and $V_0$ for the largest speed. Fix
$$
          K_0>3+C_0\big(m(V_0+1)+V_0+5\big),
$$
increasing it to work for both trees. For a chosen $r\in[2d_0,3d_0]$ write $L=L_T(r)$ and $\delta=e^{-L/8}$. We show that either of the two bounds
$$
     L\ge\sqrt T,\qquad\text{or}\qquad
     L_{K_0T}(r+2\delta)\le C_* L                               \tag{3}
$$
suffices for a tree from one start in $E_T(r)$. Here $C_*>1$ is any fixed constant, however large.

**First case.** Use exact lifts of the steps under $y=Y/M$, up to total parameter length $e^{-L/4}$ on each path. For any one path of scaled length at most $D$, the squared length of the stopped lift, averaged over starts with weight $|Y'|^2$, is bounded by
$$
                   C D^2 C_0^2 e^{-L}.
$$
This is (3) of the previous estimate with the identity function. At fixed traveled length the map of surviving starts to the lifted position is injective by path reversal, and its derivative is the ratio of initial to final $Y'$ values. Cauchy–Schwarz in traveled length and change of area give the bound. Critical hits remove only a null set since critical values translated by polygonal arcs give an area-zero set, with area-zero preimage off the discrete critical set. No stopped lift of finite length and finite $Y$ variation escapes to the edge. Summing the squared bounds for the fixed finite list gives one common start where all lifts finish within the length cutoff, by the strict gap between $e^{-L}$ and $e^{-L/2}$. Their shared initial segments agree. By (1) the error in tracking $X$ by the constant starting value is $o(1/L)=o(M^{-1/2})$.

## 3. A path estimate for the second case

Assume the second inequality in (3). All derivatives, lengths and areas with a subscript $g$ below refer to the conformal metric and area
$$
         g(w)|dw|,\qquad g^2=1+|y'(w)|^2,\qquad d\mu=g^2dA .
$$
In particular $g\ge1$ even at a critical point. Let $E=E_T(r)$ and $R_0=m(V_0+1)+V_0+5$. Use distance $d$ from $E$ with length element
$$
                       (g+R_0/\delta)|dw|.
$$
The region $d<R_0$ lies in $E_{K_0T}(r+2\delta)$ by appending a path realizing the strict distance bound. In particular it is relatively compact in the patch. We have
$$
       \mu(E)\ge C_0^{-2}e^L,\qquad
       \mu\{d<R_0\}\le C e^{C_* L}.                                \tag{4}
$$
Let $\chi$ be a Lipschitz cutoff equal to one on $d\le R_0-2$, zero for $d\ge R_0-1$, with $|\nabla_g\chi|\le C(1+1/(\delta g))$. This follows by the length bound on short straight segments. Call the transition region the band.

Choose
$$
      \eta=e^{-L/4},\qquad
      \epsilon=\max\big(L^{-2},\,\omega_X(10\eta)\big).
$$
The modulus is taken in the fixed larger patch. By (1) and the smooth logarithmic change of variables,
$$
             L\epsilon\to0,\qquad \epsilon^{-1}\le L^2.           \tag{5}
$$
For a step with velocity $v$ we use the following cost for an absolutely continuous path $\gamma$ on $0\le s\le1$,
$$
 \mathcal A(\gamma)=\int_0^1
  \left(\frac{|(y\circ\gamma)'-v|^2+|\gamma'|^2}{4\epsilon}
       +\frac{c}{\epsilon}\frac{|X'|^2}{g^2}
       +\frac{\epsilon}{\eta^2 g^2}\right)ds .                     \tag{6}
$$
In the last two terms evaluate the functions at $\gamma(s)$. We choose a small fixed $c>0$ below. Write $H_0=(C_*+3)L$. Cost $<H_0$ gives
$$
 \begin{aligned}
  \int |(y\circ\gamma)'-v|&\le 2\sqrt{\epsilon H_0}=o(1),\\
  \int g|\gamma'|&\le |v|+2\sqrt{\epsilon H_0},\\
  \int |\gamma'|&\le (|v|+2\sqrt{\epsilon H_0})\,\eta\sqrt{H_0/\epsilon},\\
  \int |(X\circ\gamma)'|&\le
              (|v|+2\sqrt{\epsilon H_0})\sqrt{\epsilon H_0/c}=o(1).
 \end{aligned}                                                       \tag{7}
$$
Indeed the $L^2$ norm of $g|\gamma'|$ is bounded by $|v|+2\sqrt{\epsilon H_0}$ by the first numerator in (6). Use Cauchy–Schwarz with the two potential terms. The third bound is $o(\delta)$ by (5). Thus each such step increases $d$ by at most $V_0+1$ for all sufficiently large $L$. With cost $<1/\epsilon$ and time at most one the same argument gives distance increase at most $V_0+2+o(1)$, since $\eta/(\delta\epsilon)\to0$. This latter estimate is used to control the band.

**One-step assertion.** Take a compact set $S$ of possible starts in $d\le m(V_0+1)$, of arbitrary measure. Suppose every path of cost less than $H_0$ starting there must end in a measurable set $B_0$ within $d<R_0$. Then
$$
                         \mu(B_0)\ge\mu(S)-o(\mu(E)).              \tag{8}
$$
The error is uniform in the compact set and the finitely many velocities.

Here are details of the estimate. Identify a complex velocity $v$ with its real vector of two entries. Let $D y$ be the real differential and set $b=(D y)^t v/g^2$. This vector field is divergence free with respect to $d\mu$, since both entries of $y$ are harmonic. Its metric norm is at most $|v|$. By conformality, the integrand in (6), for velocity $q$, is
$$
  \frac{g^2 |q-b|^2}{4\epsilon}+P,\qquad
  P=\frac{|v|^2}{4\epsilon g^2}
        +\frac c\epsilon\frac{|X'|^2}{g^2}
        +\frac\epsilon{\eta^2g^2}.                               \tag{9}
$$
In particular the first residual term is present even at critical points.

For this fixed scale extend the smooth metric, velocity and nonnegative potential outside a neighborhood of $d\le R_0-1/2$ to a large flat coordinate torus with smooth coefficients, positive metric factor and nonnegative potential. A smooth cutoff to constant coefficients suffices. We use (9) to define the cost there. No estimates on the extension are required. Choose smooth $0<f_0\le1$ equal to one on $S$, equal to $\exp(-2/\epsilon)$ outside a small neighborhood $S^+$ of $S$ contained in $d<m(V_0+1)+1/4$. For $0\le t\le1$ let
$$
       f(t,x)=\sup_{\gamma(t)=x}
          f_0(\gamma(0))\exp(-\mathcal A_{[0,t]}(\gamma)).
$$
The cost here uses the time interval indicated. At $t=0$ the value is $f_0(x)$. On the band $f\le e^{-1/\epsilon}$, since even the first arrival from $S^+$ would require distance increase at least $V_0+2+3/4$, exceeding the bound after (7). This also excludes going out through the extension first.

We use only the inequality
$$
       f_t+b\cdot\nabla f
                    \ \ge\ \epsilon|\nabla_g f|^2/f-P f.         \tag{10}
$$
For completeness, $f$ is positive and Lipschitz at each fixed scale. Taking $-\log$ gives an infimum of the initial cost plus the integral. Near-minimizers have bounded integrated squared speed by the fixed-scale coefficient bounds and comparison with constant paths. Translating a whole path on the torus changes its cost and initial value by at most a constant times the translation length using this speed bound. This gives a spatial Lipschitz bound uniform in time at that scale. For the time estimate one may stay fixed for an extra time $h$ at cost $O(h)$. Conversely, splitting off a final segment of duration $h$, a displacement $r$ there costs at least $c_1r^2/h-C_1h$ by (9). Subtract the spatial Lipschitz cost $C_2r$ and minimize to get the reverse estimate. At a point of differentiability append a short step of arbitrary velocity $q$ ending there. This gives $f_t+q\cdot\nabla f\ge-(g^2|q-b|^2/(4\epsilon)+P)f$. Maximizing after moving the $q-b$ term proves (10) almost everywhere.

We need the following weighted Dirichlet estimate on the patch at each fixed time.
$$
 \int\chi^2 f |X'|^2\,dA
  \ \le\ C\epsilon^2\left(
      \int\chi^2\frac{|\nabla_g f|^2}{f}\,d\mu
       +\int f|\nabla_g\chi|^2\,d\mu
       +\eta^{-2}\int\chi^2 f\,dA\right).                        \tag{11}
$$
Cover by squares of side $\eta$ with cutoffs supported on their doubles, equal to one on the original squares, with bounded overlap and gradients bounded by $C/\eta$. On each double subtract one value of $X$ in its intersection with the support of $\chi$. The resulting function has modulus at most $\epsilon$ there. Apply the elementary harmonic energy estimate to both entries with weight $\psi$ the product of the square cutoff, $\chi$ and $\sqrt f$. Namely testing against $\psi^2(X-X_0)$ componentwise bounds the weighted energy by $4\epsilon^2\int|\nabla\psi|^2$. All tests have compact support in the open patch. Summation and conformal invariance of the gradient integral give (11).

Multiply (10) by $\chi^2$ and integrate against $d\mu$. By divergence freedom the drift costs at most $C\int_{\rm band} f(1+|\nabla_g\chi|^2)d\mu$. Choose $c$ in (6) so small that (11) absorbs the term with $\nabla f$ into half the positive term of (10). The remaining losses per unit time are bounded by
$$
 C e^{-1/\epsilon}\left(e^{C_*L}+\delta^{-2}\right)
             + C\left(\epsilon^{-1}+\epsilon\eta^{-2}\right)
                                  =o(\mu(E)).                     \tag{12}
$$
Indeed the band terms use (4) and its Euclidean area is bounded. The terms with $g^{-2}$ integrate against ordinary area. Use (5), $\eta^{-2}=e^{L/2}$ and the lower bound in (4). Hence
$$
                      \int\chi^2 f(1,x)\,d\mu\ge\mu(S)-o(\mu(E)).
$$
Shrink $S^+$ to $S$. Outside $B_0$ the upper limit of $f(1,\cdot)$ on the support of $\chi$ is at most $e^{-H_0}$. Otherwise there are paths ending at that point from shrinking neighborhoods of $S$, of cost bounded strictly below $H_0$. At this fixed scale compactness of bounded-energy paths gives a uniformly converging subsequence with weakly converging velocities. The limit starts in $S$ and the cost is lower semicontinuous by (9), using uniform convergence of coefficients on the paths. Such paths cannot have reached the extension, by (7). This contradicts the assumption on $B_0$. Since $e^{-H_0}\mu\{d<R_0\}=o(\mu(E))$ and $f\le1$, the upper integral bound gives (8).

**Obtaining the whole tree.** Every error in (12) is absolute relative to $\mu(E)$, so (8) applies even to very small sets of starts. At a vertex of depth $j$ consider starts in $d\le j(V_0+1)$ from which its descendant tree cannot be followed with each edge cost $<H_0$. This set is measurable. Success with strict costs is open before restricting the start set, by small translations of a finite family of paths on compact subsets of the patch. At a leaf there are no bad starts. Induct backwards. For each child, the starts from which no allowed step leads to success at that child have measure $o(\mu(E))$ by (8) applied to their compact subsets, with $B_0$ the child's bad set. Every allowed endpoint is in the child's distance range by (7). Failure at the parent is the finite union of these failures. Thus there is a start in $E$ with a whole successful tree. After each branch point make separate choices from the very same endpoint. This proves the path requirements in the second case of (3).

## 4. One scale for both points

We give the counting argument since (3) allows a large fixed **factor** increase in the logarithm of area. Put $T_n=K_0^n$, $L_n(r)=L_{T_n}(r)$. Choose $C_*>2$ with
$$
                         \log(C_*/2)>4\log K_0.
$$
Call $n$ bad for a patch if neither inequality of (3) holds at any $r\in[2d_0,3d_0]$. Then $L_n(r)<\sqrt{T_n}$ throughout and
$$
            L_{n+1}(r+2e^{-L_n(r)/8})>C_* L_n(r).
$$
Except on a set of $r$ of length $o(1)$ this gives $L_{n+1}(r)\ge(C_*/2)L_n(r)$. Indeed on $j\le L_n(r)<j+1$ failure of the latter places $L_{n+1}(r)$ below $C_*(j+1)/2$, while $L_{n+1}(r+2e^{-j/8})>C_*j$. For $j>1$ monotonicity restricts these $r$ to length at most $2e^{-j/8}$. Sum from $\lfloor L_n(2d_0)\rfloor$ to infinity. No continuity in the radius is needed.

For all sufficiently large $n$ average
$$
                   \log\min(L_n(r), C_*\sqrt{T_n})
$$
over $[2d_0,3d_0]$ with normalized length. The average can decrease by at most $o(1)$ per step, since $L_{n+1}(r)\ge L_n(r)-2\log K_0$ by inclusion and the minimum of $L_n$ tends to infinity. At a bad step it increases by at least $\log(C_*/2)-o(1)$ by the preceding estimate, also with the cutoff since the current value of $L_n$ is below $\sqrt{T_n}$. The average at $N$ is at most $\log C_*+(N/2)\log K_0$. Thus the upper proportion of bad indices is at most $\log K_0/(2\log(C_*/2))<1/8$. The two patches have arbitrarily large common good indices. They need not use the same radius or the same case of (3).

Choose these indices after fixing each pair of patches, $C_0$ and the finite paths. Then take patches shrinking to their points and $C_0\to\infty$. To approach the patch bases along fixed horizontal lines one may first traverse the portion up to the fixed depth $d_0$ for that stage. Its finite variation in $Y$ can be made negligible compared to $M$ by choosing the index sufficiently large. The subsequent path to the start costs at most $T=M/C_0$ in $Y$ variation. This gives all the stated initial bounds, with $Y/M=o(1)$ there up to an immaterial fixed additive base.

## 5. Why the detours preserve the analytic argument

We specify the estimates so that the use of approximate paths is explicit. Use the notation of Section 3 of the edge proof. For either chosen point let $Q_1=X_*$ and $Q_2=Z_*$ denote its limiting coordinates, $d_*=Q_2-Q_1$, $p=k^2/4$ and
$$
        N=\sqrt{p|d_*|M},\qquad
        y_0=\frac{d_*}{|d_*|}\frac{Y-Y(w_b)}{M},
        \qquad X_0=\frac{\xi-Q_1}{d_*}.
$$
Here $w_b$ is the fixed base for the physical horizontal derivative with nonzero change on a loop around all the material, and $\xi$ is the projected horizontal coordinate on the chain of charts. Work with the scalar complex total $V$ and its horizontal derivative $D$ in the local coordinate $s$. The two zeros on the chain are at $X(w)$ and $w-2l$ in their respective charts. The actual equation and the integrated identity
$$
 \partial_w(e^{-N\zeta X_0+Ny_0/\zeta}D)
       =(Ny_0'/\zeta)\partial_s(e^{-N\zeta X_0+Ny_0/\zeta}V)
$$
remain exact along our absolutely continuous paths, by the chain rule on their compact images. The parameter paths need not be inverse branches.

Normalize the intended tree by the rotation in $y_0$. For each closed quadrant of $\zeta$ use the two steps $-s_0\sigma,-T_1\xi_1$, where $\sigma=1$ on the right and $-1$ on the left, and $\xi_1$ is the unit vector inside the quadrant at a small fixed angle from the imaginary axis. These are the steps in [(13)–(16) of the four-path argument](inner-boundary-without-growth-bounds.md). The first step on either side is shared. The constants $s_0,T_1$ are fixed before selecting scales. By (2) the scaled paths stay uniformly within $o(1)$ of these broken lines, with bounded variation, and their prefixes before the first step have variation $o(1)$. Thus the upper bounds on $\Re(y_0/\zeta)$ along the lines and at the ends change by $o(1)$ on each fixed compact annular band of the $\zeta$ plane. On the real axes the common portions of the two integrals cancel exactly. On the tails the strict exponential damping persists. The same upper bounds with $o(1)$ error hold on the comparison sectors for the imaginary axes.

For the field estimates recall the primitive bound of the edge proof. On the chain of charts, with norm weighted by $e^{-h\,\mathrm{dist}(s,s_{\rm center})}$, the primitive based at a zero at distance at most $\tau$ from the center has norm at most $C e^{h\tau}/h$. Integrate along the shortest pieces of the chain, splitting at the closest point to the center. The estimate applies to the primitive of $D$ multiplied by the bounded chart derivatives. Motion of the center costs a factor at most $e^{h\,\mathrm{length}(\mathrm{center})}$. Thus integration of the mixed equation bounds growth by
$$
       \exp\left(h\,\mathrm{length}(\mathrm{center})
                    +C N^2\mathrm{var}(y_0)e^{h\tau}/h\right).
$$
On the approach use the regular moving zero for the center, with $\tau=0$ and $h=N\sqrt{\mathrm{var}(y_0)+1/N}$. This costs $e^{o(N)}$ on the whole fixed chain since the length in $w$ is bounded. During the steps both fixed endpoint values cost $e^{o(N)}$ using their corresponding centers. In the second case of (3) take the actual zeros. In the first case take the actual regular zero and the constant starting value of $X$ for the other, with $\tau=o(1/N)$. In both cases use $h=N/\sqrt\alpha$ where $\alpha\downarrow0$ bounds the center lengths, their distances from the limiting endpoints and $N\tau$. This also pays for evaluating a primitive at a fixed endpoint. Using the regular zero alone and $h=N\sqrt{1+\mathrm{var}(y_0)}$ gives $e^{(C\sqrt{1+s_0+T_1}+o(1))N}$ on the whole chain. These estimates use exact zero identities, even when the center is only approximate.

It follows that the estimates (16) of the four-path argument hold here. Indeed one chooses the same large terminal damping with a strict margin on the fixed bands. The integral bounds use total variation and the upper bounds of $\Re(y_0/\zeta)$ just verified. The comparison by the maximum principle on the sectors adjacent to the imaginary axes then uses only those bounds and the integrated identity. In particular the two coefficients have subexponential bounds in $N$ on their quadrants and exponentially small differences on the common axes.

Now apply the [Cauchy integral and jump argument (17)–(19)](inner-boundary-without-growth-bounds.md) in the form of Section 3 of the edge proof. The Cauchy integrals of $D(s,w_b)$ with denominators $\xi(s)-Z_{\rm test}$ for the two chains have approximations with exponential accuracy on a distant disk and subexponential growth along fixed continuation chains avoiding the endpoints. Both $N$ values are fixed multiples of $\sqrt M$. Subtract at this common scale. The middle portions cancel, leaving the Cauchy integrals along two short segments in endpoint charts. Continuing across the physical segment in two ways gives a jump equal up to sign to $2\pi i$ times the physical horizontal derivative. In the approximations only the angle term of the encircled endpoint survives this difference. On a further loop around all material with winding zero about that endpoint the surviving term returns unchanged. Propagating the exponentially small errors along the fixed disks forces the derivative to return unchanged as well. This contradicts the nonzero change of the chosen derivative from the logarithmic term of the radiating Green kernel. The contradiction proves the theorem.

## 6. An example and the remaining restriction

Take $a=1/2$, $\rho=1/4$, $n_j=2^{2^j}$ for $j\ge1$, and
$$
    F(t)=t+\gamma\sum_{j\ge1}
           \left[e^{\sqrt{n_j}}(\rho/t)^{n_j}
                     +\frac{(\rho t)^{n_j}}{j\,2^j}\right].
$$
For small positive $\gamma$ the divided differences of the perturbation have modulus below one on $0.49\le|t|\le1.01$, by factoring the differences of the powers there and summing the bounds. The map is therefore regular and injective there. On the outer side use $u=\rho t$ and split the positive powers at $n_j=|u-u'|^{-1/2}$. The lower powers contribute $O(\sqrt{|u-u'|})$ and the tail is bounded by $C/(\log(1/|u-u'|)\log\log(1/|u-u'|))$. This gives (1). The modulus is not Dini. At angular step $\pi/n_j$ the Fourier coefficient of the boundary difference at order $n_j$ has modulus $2\gamma/(j2^j)$. Use this lower bound for the modulus on the intervals $[\pi/(\rho n_j),\pi/(\rho n_{j-1})]$ for large $j$. Each interval contributes at least $c/j$ to the Dini integral. The Fourier coefficients therefore also exclude every stretched exponential bound in the previous estimate.

Both circles are natural boundaries. At dyadic fractions of a turn the high powers on each side have the same phase, giving unbounded radial derivatives from inside the annulus as the corresponding circle is approached. On the inner side even the minimum modulus tends to infinity along the radii $\rho\exp(1/(2\sqrt{n_j}))$ by the dominating $j$th term, as in the example of the edge proof.

The [finite checks](check_short_detours.py) verify the cost decomposition, the powers used in the scale estimates and the example's coefficient bounds. The proof of the path estimate is analytic. Its use of (1) is essential to the estimates here. In (7) the error bound needs $\epsilon L\to0$, while (11) uses an oscillation bound of size $\epsilon$ on squares of side $e^{-L/4}$. Arbitrary continuity alone need not give both. The theorem also leaves open obstructions at isolated points after continuation through the paired arcs, and does not cover arbitrary gap geometries.
