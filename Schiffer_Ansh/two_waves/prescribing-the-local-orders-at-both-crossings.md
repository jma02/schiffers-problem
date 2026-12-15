# Prescribing the local orders at both crossings of two strictly convex walls

Let $k>0$ and $\alpha=p\pi/q$ with $0<p<q$ and $\gcd(p,q)=1$. Let
$$
                L=\lfloor(q-1)/2\rfloor,\qquad 1\le h<L.
$$
Choose **any** distinct positive multiples $n_1<\cdots<n_h$ of $q$.

**Theorem.** There are two real analytic strictly convex closed planar walls, meeting transversely at exactly two points with tangent lines making angle $\alpha$ modulo the choice of rays and orientation, with the following property at **each** crossing. The real vector space of local analytic solutions of
$$
                           (\Delta+k^2)u=0
$$
vanishing on both wall arcs has dimension exactly $h$. There is a basis with respective vanishing orders $n_1,\ldots,n_h$. Every nonzero solution in the space has order in this list. The walls can be made symmetric under reflection in the perpendicular bisector of the segment joining the two crossing points.

In particular, for **every** reduced denominator $q\ge11$ one can realize exactly four independent local solutions of any four permitted orders. For example at $\pi/11$ one may take orders $11,22,33,44$. This matters because equality of the complete patterns for two distinct prescribed plane waves, even opposite ones, would give four independent real solutions at an exposed crossing by [the independence argument](orthogonal-crossing.md). Thus neither convexity nor requiring that the walls be analytic all the way around makes that local condition contradictory.

The construction uses a common analytic change of coordinate taking two straight lines to the two arcs. In this class, when the first compatibility equation is nontrivial, the [polynomial test at a crossing](polynomial-test-at-any-crossing.md) bounds the dimension by $L-1$. The theorem attains that bound. We prescribe all the higher compatibility conditions needed to achieve the chosen dimension, and prove convergence for the resulting solutions. Section 5 shows that the same local conclusions are compatible with global distinguishability at the very frequency used in the construction. A local solution here need not be the restriction of a scattering solution.

## 1. A triangular system for simultaneous zeros

Use $z=x_1+ix_2$ and take $z=F(w)$ with $F(0)=0$, $F'(0)=1$. We first construct the Taylor coefficients of $F$ at zero. The arcs are the images of the real line and $e^{i\alpha}\mathbb R$. Put $v=\bar w$ on the plane, treat $w,v$ independently in series, and write
$$
       F'(w)=\sum_{j\ge1}a_j w^{j-1},\qquad
       \tau=-k^2/4,\qquad U_{wv}=\tau F'(w)\overline{F'(\bar v)}U .
$$
The first homogeneous term of a solution vanishing on both rays is harmonic. Its degree $n$ is a positive multiple of $q$ and after scaling it is $r^n\sin(n\theta)$ in $w=r e^{i\theta}$.

For each such $n$ construct a real series $B_n$ with that first term. A monomial $c w^A v^B$ contributes
$$
           \frac{c\tau a_j\bar a_l}{(A+j)(B+l)}
                             w^{A+j}v^{B+l},\qquad j,l\ge1           \tag{1}
$$
to later mixed terms. At degree $N>n$ the two pure terms amount to $r^N(C\cos(N\theta)+S\sin(N\theta))$. Choose $C$ to cancel the first trace. When $q\nmid N$, choose $S$ to cancel the second too. When $q\mid N$, set $S=0$ and retain the residual second trace. Write $E_m(n)$ for the coefficient of $r^{n+m}$ of this second trace at $m=q,2q,\ldots$. It is real, with no sign divided out. All steps are linear in the starting data. In particular every formal solution with both traces zero has a unique expansion
$$
                  U=\sum_{j\ge1} c_j B_{jq}.
$$
Indeed at each degree the only possible freedom is the coefficient of the sine at a multiple of $q$. The remaining equations, indexed by $r=1,2,\dots$ for the trace of degree $(r+1)q$, are
$$
                 \sum_{j=1}^r E_{(r+1-j)q}(jq)c_j=0 .                \tag{2}
$$

For every fixed analytic $F$ there are constants $C,D$ such that
$$
                        |E_m(n)|\le \frac{C D^m}{n+1} .               \tag{3}
$$
The same estimate holds for the sum of absolute monomial coefficients of $B_n$ at each positive offset $m$. In fact $(A+j)(B+l)\ge A+B+1\ge n+1$ in (1), and the trace correction costs a factor bounded in terms of $q$, since the nonzero sines have a positive lower bound. Use the factor $1/(n+1)$ at the first integration on each path of the recursion. Further integrations can discard this gain. Summing absolute coefficients with weight $t^m$ for small $t>0$ gives a convergent geometric bound since $C_q|\tau|(\sum_{j\ge1}|a_j|t^j)^2<1$. One can apply this first to partial sums. This proves (3) and convergence of each $B_n$ on a common small bidisk. At fixed $m$ the coefficients are polynomials in the real and imaginary parts of a finite jet of $F$. On bounded sets of that jet the same $O_m(1/(n+1))$ bound holds for their first and second derivatives by the finite recursion.

## 2. Independent variations at each step

At $F(w)=w$ all $E_m(n)$ vanish and
$$
       B_n=R_n(r)\sin(n\theta),\qquad
       R_n(r)=r^n\sum_{j\ge0}\frac{\tau^j r^{2j}}{j!(n+1)_j}.
$$
Here $(a)_j$ is the rising factorial. For $m$ a positive multiple of $q$ and $1\le i\le L$ vary $F$ by adding a real coefficient times $w^{d+1}$, where $d=m-2i$. In particular $m-q<d<m$. We claim
$$
  \partial_d E_m(n)=n\cos(n\alpha)\sin(d\alpha)\,
            \frac{\tau^i(d)_i}
                 {i!\prod_{l=1}^i\big(n(n+m)+l(m-l)\big)} .           \tag{4}
$$
All earlier residuals are unaffected by this variation, even at a general chart, by degree in (1).

Here is a derivation that includes the sign in (4). Use the physical solution $B_n\circ F^{-1}$ in complex notation for the two real coordinates. On differentiating at the identity, its variation solves the ordinary Helmholtz equation and vanishes on the first ray, which the real perturbation preserves. The second ray moves in angle by $r^d\sin(d\alpha)$ to first order. Its radial change has no effect on a zero trace. The resulting variation of the second trace is the sum of the variation of the physical solution on the fixed ray and
$$
                        n\cos(n\alpha)\sin(d\alpha)\, r^d R_n(r).
$$
The first summand is a sum of $R_j(r)\sin(j\alpha)$, since a regular Helmholtz series vanishing on the real axis has only sine modes. In the triangular radial basis $R_j$ it contributes nothing at $j=n+m$. All earlier trace coefficients vanish to first order, so at the target degree the ordinary coefficient equals the radial basis coefficient. The argument can equally be made on finite jets by the Helmholtz recurrence.

In this basis
$$
 r^d R_n=\sum_{i\ge0}
       \frac{\tau^i(d)_i}{i!(n+1)_i(n+d+i)_i} R_{n+d+2i}.             \tag{5}
$$
Indeed for $\Theta=r\partial_r$ the operator $\Theta^2-4\tau r^2$ has $R_n$ as eigenfunction with eigenvalue $n^2$, and $(\Theta-n)R_n=2\tau rR_{n+1}/(n+1)$. Apply the operator minus $(n+d)^2$ to $r^d R_n$. The result is $4d\tau r^{d+1}R_{n+1}/(n+1)$. Thus the coefficient at $i\ge1$ is $d\tau/[i(n+1)(n+d+i)]$ times the coefficient at $i-1$ for $(n+1,d+1)$. This proves (5) and then (4).

For any $b\le L$ distinct positive multiples $n$ of $q$, the matrix of (4) with those rows and $i=1,\ldots,b$ is invertible. The row and column factors are nonzero since $q\nmid d$. With $X=n(n+m)$, clear the first $b$ denominator factors on each row. The columns become polynomials of degrees $b-1,b-2,\ldots,0$ evaluated at distinct $X$. This is the needed independence.

## 3. Prescribing the kernel and proving convergence

Take $F(w)=w+\epsilon H(w)$ for a polynomial $H$ starting at degree two and real $\epsilon$ near zero. In the finite system (2) through row $r_{\max}=n_h/q$, divide every entry by $\epsilon$, extending analytically to zero by the variation in direction $H$. Set $I=\{n_1/q,\ldots,n_h/q\}$. We prescribe the diagonal variation first.

Let $X_j=n_j(n_j+q)$ and take the rational function
$$
       R(X)=\frac{\prod_{j=1}^h(X-X_j)(X+1)^{L-1-h}}
                          {\prod_{l=1}^L (X+l(q-l))}.
$$
By (4) choose the real coefficients of $H$ at $d+1=q-2i+1$, $1\le i\le L$, so the diagonal at $\epsilon=0$ is
$$
               \lambda\,n\cos(n\alpha)R(n(n+q)),\qquad n=rq,        \tag{6}
$$
where $\lambda$ is any fixed nonzero real number. Indeed, after clearing the denominator the $L$ columns span all polynomials of degree at most $L-1$. Formula (6) holds for every $r\ge1$.

We arrange that the quadratic coefficient of $H$, denoted $c_*$, has both $\Im c_*\ne0$ and $\Im(c_* e^{i\alpha})\ne0$. These correspond to nonzero curvature on both lines. To do so first add $i w^2$ to $H$. For even $q$ this gives no diagonal variation at offset $q$ since the angular displacement has odd order one and the radial shifts are even. Here $c_*=i$ works since $\cos\alpha\ne0$. For odd $q$ this contribution merely changes the column for $d=1$. Indeed for a complex coefficient $\gamma$ in place of a real one the angular factor $\sin(d\alpha)$ in (4) becomes
$$
           \Im(\gamma e^{id\alpha})-\cos(m\alpha)\Im\gamma .
$$
The physical solution variation then cancels the first trace by its cosine terms, giving the extra term. For $m=q,d=1$ the proof is unchanged at the identity since there are no earlier positive resonant offsets. Adjust the real part of $c_*$ to compensate. It changes nontrivially with $\lambda$ since the numerator of $R$ does not vanish at $X=-L(q-L)$, and only column $i=L$ has that pole. Choose $\lambda$ avoiding the single value making the second curvature zero.

The diagonal is now zero precisely at indices in $I$. Vanishing there alone need not give the desired kernel. We eliminate every other index of the finite system by solving its row for the coefficient with the same index. The remaining matrix on $I$ is lower triangular. We require **all** its entries on and below the diagonal to vanish. We next describe why this is possible, first at $\epsilon=0$.

For row $r$ and column $j$ in $I$, group the required entries by $m=(r+1-j)q$. After elimination each entry is the original entry plus terms involving only smaller offsets. To see this, a substitution through an intermediate index strictly between $j$ and $r$ uses shorter index differences and inverses of nonzero diagonal entries. Equivalently, in the Schur complement every correction path goes strictly through at least one such intermediate index. At $m=q$ there is no correction. For each $m>q$ with $b$ required entries there are $b$ distinct column indices $j$ and $b\le h$. Use the real coefficients of $H$ at $d+1=m-2i+1$, $1\le i\le b$. They have no effect on smaller offsets and, at $\epsilon=0$, vary the current entries by the invertible matrix (4). In increasing order of $m$, solve for these coefficients. Only finitely many are needed. Take all unused coefficients zero.

At this solution the derivative of all required entries with respect to the selected coefficients is block lower triangular. For the diagonal equations use just the first $h$ real columns of (4), holding the others fixed. The other diagonal blocks are the invertible matrices just described. The real analytic implicit function theorem gives a polynomial $H_\epsilon$ with coefficients close to these values for which the entire remaining matrix is zero for all small $\epsilon$. The two curvature conditions persist.

Fix a sufficiently small nonzero $\epsilon$. There are no new diagonal zeros at larger indices. In fact at all multiples $n=rq$ the divided diagonal differs from (6) by $O(|\epsilon|/(n+1))$, uniformly by the last assertion of Section 1. Off $I$ the modulus of (6) times $n+1$ has positive infimum, since it tends to $|\lambda|$ and is never zero there. Hence
$$
                   |E_q(n)|\ge c_\epsilon/(n+1)
                              \quad (n/q\notin I).                    \tag{7}
$$
The finite elimination gives arbitrary coefficients at the indices of $I$. Beyond $r_{\max}$ all further rows determine the new coefficient uniquely. In particular a basis can be taken with the leading indices exactly $I$.

This formal construction converges. Indeed put $b_j=|c_j|/(jq+1)$ for the coefficients of (2). For $r>r_{\max}$, (3) and (7) give
$$
                    b_r\le C_\epsilon\sum_{j<r}D^{(r+1-j)q} b_j .
$$
This gives at most geometric growth by induction, choosing a majorizing geometric ratio sufficiently large to make the resulting sum of ratios less than one. The common absolute majorant of Section 1 now gives convergence of $\sum c_j B_{jq}$ on a smaller bidisk. The resulting real analytic solutions have exactly the asserted dimension and leading orders.

Only a finite jet of the chart matters for this conclusion. In fact the entries through row $r_{\max}$ use offsets at most $n_h$, and all higher diagonal entries use offset $q$. In (1), an offset $m$ uses only coefficients of $F$ through degree $m-1$. Thus any analytic chart with the same jet through degree $n_h+1$ has the same conclusion, allowing the constants of convergence to change.

## 4. Closing both walls and treating the other crossing

Denote the local chart of Section 3 by $F$, its quadratic coefficient by $c$ and the retained degree by $N=n_h+1$. Compare it with
$$
                   F_0(w)=\frac{w}{1-cw}.
$$
The two lines, compactified by their common point at infinity, map to genuine circles meeting transversely at $0$ and $-1/c$, since $\Im c$ and $\Im(c e^{i\alpha})$ are nonzero. Put
$$
 T(w)=\frac1{|c|^2\bar w},\qquad
 J(z)=-1/c-(\bar c/c)\bar z .
$$
Here $T$ preserves the two lines individually and interchanges $0,\infty$. The map $J$ is reflection in the perpendicular bisector of the two intersection points, and $F_0\circ T=J\circ F_0$.

Let $A(w)$ be the Taylor polynomial through degree $N$ of $F-F_0$, starting at degree three. Choose $M>2N+2$ divisible by $2q$. For $\delta>0$ put
$$
      B_\delta(w)=\frac{A(w)}{1+(w/\delta)^M},\qquad
      \mathcal F(w)=F_0(w)+B_\delta(w)
                        -(\bar c/c)\overline{B_\delta(T(w))}.         \tag{8}
$$
The last term is rational in $w$ and vanishes at zero to order at least $M-N$. Thus $\mathcal F$ has the required jet there and satisfies $\mathcal F\circ T=J\circ\mathcal F$.

Both corrections in (8) tend to zero in $C^2$ along both compactified lines. Indeed for $w=e^{i\theta}r$, $\theta=0,\alpha$, the denominator of $B_\delta$ is $1+(r/\delta)^M$. For a term of degree $j\ge3$, scaling $r=\delta t$ gives bounds $O(\delta^{j-l})$ for derivatives of orders $l=0,1,2$ in the finite chart. Near infinity use $1/r$ and the vanishing of order $M-j$ there to get $O(\delta^M)$ bounds. The second correction is obtained by a fixed smooth diffeomorphism of each compactified line and a real isometry on values.

For sufficiently small $\delta$ the images are embedded, real analytic and strictly convex, by $C^2$ closeness to the two circles. In detail, regularity and the sign of curvature persist by compactness. Local injectivity is uniform on short arcs and pairs of parameters a fixed distance apart remain separated. There are no extra intersections away from the two marked pairs by compactness, and near each marked pair the two tangents remain transverse with a unique intersection by the local graph theorem. The marked points are fixed. The jet argument now applies at zero, and the reflection $J$ transfers the same space and orders to the second crossing since the Helmholtz operator is invariant under rigid motions. This proves the theorem.

## 5. A check on what the local result can decide

One can keep the two local dimensions and orders while ensuring that **even a single prescribed plane wave distinguishes** the two solids. In this variation we do not require the reflection symmetry. Starting with (8), precompose $\mathcal F$ by
$$
                 g_t(w)=w+t\,\frac{w^s}{1+w^{M'}},
$$
where $s>N+1$ and $M'>s+N+2$ are multiples of $2q$, and $t$ is small and real. This preserves the required jet at zero. In the reciprocal chart $v=1/w$ the change $1/g_t(1/v)-v$ vanishes to order $M'-s+2$, so it also preserves the jet at infinity after using the reflection to compare with the zero chart. Thus Section 3 still applies at both crossings. The first wall stays fixed because $g_t$ maps the compactified real line diffeomorphically onto itself. Both walls remain strictly convex and meet only at the two fixed points.

The second wall moves with normal velocity of constant strict sign off the two crossings. In the parameter plane the determinant of the tangent and velocity along $w=e^{i\alpha}r$ for the map $g_t$ is
$$
          \frac{r^s\sin((s-1)\alpha)}{1+r^{M'}} .
$$
Indeed the perturbation and its $r$ derivative are parallel there. The sine equals $-\sin\alpha$ and $s$ is even. Composition with $\mathcal F$ multiplies this determinant by $|\mathcal F'|^2>0$ at finite parameters for sufficiently small $t$, by regularity on the compactified line. In fixed tubular coordinates of the initial second wall the normal graphs are therefore strictly ordered away from the two crossings. This follows by differentiating the height at fixed footpoint, which removes just a tangential velocity, and using positivity of the projection derivative. The two exceptional footpoints are fixed.

Consequently the open lens inside the second wall and outside the first varies strictly by inclusion, with a nonempty open change between any two parameters. These lenses are connected since the two strictly convex walls meet transversely just twice. Each fixed Dirichlet eigenvalue, counted with multiplicity, is strictly monotone along the inclusion. Indeed extend the first $j$ eigenfunctions of the smaller lens by zero to the larger and take a nonzero combination orthogonal to the first $j-1$ eigenfunctions of the larger one. Equality of the $j$th eigenvalues would make that combination an eigenfunction of the larger lens vanishing on an open set. This contradicts unique continuation. Only finitely many indices can attain $k^2$, by comparison with a fixed enclosing disk. Hence only finitely many parameters can have $k^2$ as a Dirichlet eigenvalue of that lens.

For every other parameter the two obstacles are distinguished by every single plane wave at $k$. Indeed their union is star-shaped about a common interior point, so equality of patterns gives equality in the entire common exterior. The total field of the first obstacle then vanishes on the lens boundary and gives a nontrivial Dirichlet eigenfunction there, impossible.

**What worked.** The first nonzero diagonal controls all sufficiently high orders. The finitely many couplings between its selected zeros can be canceled independently, after which the series converge. A rational correction realizes the required jets at two crossings without losing strict convexity.

**Where this stops.** The local four-solution test alone cannot settle these crossing angles, even when imposed at every crossing. Section 5 illustrates the missing global conditions. The construction has not produced two incident plane waves with equal far fields.

[Exact checks](check_prescribed_crossings.py) compare (4) with the independent recursion (1) in prime fields and test the invertibility of the blocks for selected angles. The proof for general indices is in Sections 1–3.
