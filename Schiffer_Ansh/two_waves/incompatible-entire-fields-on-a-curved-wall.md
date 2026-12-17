# Two types of entire fields cannot share a curved wall

Let $n\ge2$, $k>0$, and
$$
       H_g(x)=\int_{S^{n-1}}e^{ik\theta\cdot x}g(\theta)\,dS(\theta).
$$
Real analytic densities below may take complex values. Consider
$$
       F(x)=\sum_{j=1}^m c_j e^{ik a_j\cdot x}+H_f(x),
             \qquad G(x)=H_g(x),                                  \tag{1}
$$
with distinct unit vectors $a_j$, $m\ge1$, all $c_j\ne0$, analytic $f,g$ and $g\ne0$. There is no independence or angle condition on the directions. We call the sum in (1) the atomic part.

**Theorem 1.** If $F,G$ both vanish on a connected $C^2$ hypersurface patch, it lies in an affine hyperplane. They cannot both vanish on the boundary of a nonempty bounded open set, even without a regularity assumption on that set.

In particular, if a sound-soft obstacle has a nonzero nonscattering Herglotz wave with real analytic density, **every finite collection of distinct incident plane waves gives independent far fields modulo the range on real analytic densities**. Indeed a dependence gives $F$ in (1) with zero far field for that obstacle, hence zero trace by Rellich's lemma. Apply Theorem 1 with the given nonscattering wave $G$.

**Theorem 2 (application to two prescribed waves).** For a fixed bounded connected open region $C$ let $h$ be the real dimension of its Dirichlet eigenspace at $k^2$. Let $t$ be the dimension of the subspace consisting of restrictions of real entire Helmholtz solutions. Suppose $h-t=3$. There are only finitely many choices of an admissible sound-soft obstacle $D$ and a pair of distinct incident directions for which $C$ lies in the exterior of $D$ and both total fields vanish on $\partial C$. This includes opposite waves and allows arbitrary auxiliary material and **arbitrary $h$**. One may include all competitors giving the same two patterns. If $h-t<3$ there are no such choices.

Thus a restriction in [the earlier fixed-region result](entire-gap-solutions-and-unrestricted-arrays.md) can be removed. We do not need every entire extension to have analytic angular density. We only have to control differences of particular entire fields obtained from the measurements. We prove this application in Section 6.

## 1. A two-dimensional section

Scale to $k=1$. In proving Theorem 1 we may take both fields real on real space. Take the real or imaginary part of $F$ retaining a nonzero atomic part, combine equal frequencies and delete zero coefficients. For $G$ retain a nonzero part, possible by Fourier uniqueness for the angular measure. The resulting atomic directions in $F$ occur in opposite pairs with conjugate coefficients, and the densities have $g(-\theta)=\overline{g(\theta)}$ and likewise for $f$.

Suppose there is a common nonplanar patch. Choose a point $x_0$ of nonzero second fundamental form. We will use an affine two-plane through $x_0$ containing a unit vector $v$ close to one of the active atomic directions, transverse to the patch, with a curved section there. Write $L$ for its parallel linear plane. We impose these additional conditions.

* The orthogonal projections of the active directions onto $L$ are nonzero, pairwise distinct, and no three are collinear.
* The great circle in $L$ is not contained in the zero set of $g$. At each zero on this circle the first nonzero Taylor term on the **sphere** has the form $c\,\ell^m$ for $c\ne0$, a real linear form $\ell$ on the tangent space and a positive integer $m$, with $\ell$ nonzero on the circle tangent. Here and in the local calculations below $m$ denotes the vanishing order.

Here is a deterministic justification of the choices. The first condition removes finitely many proper algebraic conditions on two-frames, since three distinct sphere points are never collinear. For the second, at a zero of order $m$ consider the real gradients of all real and imaginary derivatives of order $m-1$ in local coordinates. At least one is nonzero. Where two are independent the order-$m$ zeros are locally contained in a codimension-two smooth submanifold by the implicit function theorem. Where the rank is one the symmetric Taylor tensor has every contraction in one direction in the dual space, hence is a multiple of the $m$-th power of that real form. Here the order-$m$ zeros lie locally on a smooth hypersurface with that normal. These are countable collections of local tests by a countable chart cover, taking each $m$ separately. One may avoid the codimension-two pieces and require transversality to the hypersurface pieces simultaneously. Indeed in the manifold of ordered orthonormal two-frames, marking the circle point and the tangent there gives a unit tangent frame on the sphere and a phase. Requiring the marked point to lie on a codimension-two piece, or on a hypersurface with tangent direction in it, costs two dimensions before forgetting the phase. The resulting exceptional sets of frames are covered by countably many smooth images of compact patches of lower dimension, each nowhere dense by the elementary volume bound for a Lipschitz image. Apply the Baire theorem in any open frame patch. For $n=2$ the second condition holds directly by one-variable analyticity and the first by the circle geometry.

The transverse curved section and the required nearness of $v$ are open conditions with nonempty intersection. Choose a transverse $v$ near the desired atom, and span with it a tangent direction of nonzero normal curvature. In coordinates $x=x_0+s v_1+t v$ on the section, where $v_1$ is a real unit vector in $L$ perpendicular to $v$, we can arrange
$$
        F(x_0+s v_1+t v)\ne0 \quad
                      (s\in\mathbb R,\quad |\Im t|=M)             \tag{2}
$$
for a fixed $M>0$, with unrestricted $\Re t$. Indeed at $v$ equal to the atom the corresponding exponential dominates at $\Im t=-M$ for large $M$. After division by $e^M$ all other atom bounds tend to zero, and the integral bound tends to zero by dominated convergence since the atom is a set of spherical measure zero. The opposite atom works on the other side. The strict inequalities persist on an open neighborhood of $v$ for this fixed $M$.

Identify the complexified section with $\mathbb C^2$. Let $X$ be the curve part of the common zero set there after discarding all straight complex line components. We use only the elementary local facts that $X$ is closed, is locally a finite union of analytic curve branches and has no isolated points. Indeed the two entire functions have common curve factors locally by Weierstrass preparation and factorization, and other intersections are isolated. A branch lying in a line gives the whole line by analytic continuation of both restrictions. Deleting such components locally leaves a closed analytic union, keeping intersections belonging to surviving branches. The restriction of $F$ is nonzero by (2), and the restriction of $G$ is nonzero by the expansion in Section 2 and the choice of circle. The curved real section supplies a point of $X$ with $s,t$ real, since a genuinely curved arc cannot be covered locally by finitely many lines and isolated points.

There must be a sequence in $X$ with $s$ real, $|\Im t|<M$ and unbounded real part of the **spatial point**. Otherwise this part of $X$ is compact by (2). Its projection to real $s$ is nonempty and open as well as compact. Openness follows by the open mapping theorem on a local branch, since $s$ cannot be constant on a branch after deletion of the lines. We will rule out any such sequence with bounded imaginary spatial part.

## 2. Angular asymptotics on the section

Absorb the translation by $x_0$ in the coefficients and both densities. It multiplies a density by a nonzero analytic phase, preserving the zero condition in Section 1. Take the limiting unit direction $e$ of the escaping real parts after passage to a subsequence, and a perpendicular unit vector $e'$ in $L$. Write
$$
        E(\eta)=e\cos\eta+e'\sin\eta,\qquad
        a_j\cdot e=\alpha_j,\qquad a_j\cdot e'=\beta_j .
$$
Below $F,G$ are evaluated in translated coordinates. Put $d=n-1$. For a real $T\to+\infty$, bounded complex $u$ and small complex $\eta$, put $r=T+u$. For every fixed integer $J\ge0$,
$$
 G(r E(\eta))=r^{-d/2}\sum_{\pm}e^{\pm i r}
       \left(\sum_{l=0}^J r^{-l} A_{\pm,l}(\eta)
                                    +O(T^{-J-1})\right).            \tag{3}
$$
Here one may equivalently put the single error outside the sign sum. All estimates are uniform on smaller complex neighborhoods. In particular $A_{+,0}(\eta)=c_d g(E(\eta))$, $c_d\ne0$, and the minus coefficients are the conjugates at $\bar\eta$. The same holds for $H_f$.

We give the details that matter for zeros of the leading coefficient. For real $\eta$ rotate the integration sphere to fix the phase axis $e$, so only the density depends on $\eta$. This formula remains valid for small complex $\eta$ by holomorphic continuation, since the real analytic density on the compact sphere extends to a complex neighborhood in the complexified sphere. This step keeps the integral term polynomially bounded even when individual atoms grow exponentially. Away from the two poles integrate by parts to any order, using $T$ as large real parameter and $e^{iu\theta\cdot e}$ as a bounded smooth factor. At the positive pole take orthonormal tangent coordinates $y$ with first direction $e'$, so the sphere point before rotation is
$$
                 (1-|y|^2/2)e+\sqrt{1-|y|^2/4}\ y .
$$
The Jacobian is smooth with value one at zero. With a smooth cutoff equal to one near the pole, let the amplitude including this Jacobian be $b_\eta(y)$. The coefficient at order $l$ is
$$
           A_{+,l}=c_d\frac{(-i/2)^l}{l!}\Delta_y^l b_\eta(0).
                                                                    \tag{4}
$$
For example this expansion follows by Fourier inversion of the cut-off amplitude against the Gaussian $e^{-ir|y|^2/2}$. For real $r>0$ insert a positive Gaussian damping and take its limit. The transformed multiplier after the constant $c_d r^{-d/2}$ is $e^{i|\xi|^2/(2r)}$. Taylor's formula and rapid Fourier decay give the stated error. For bounded complex $u$, first use the real parameter $T$ with $e^{-iu|y|^2/2}$ in the amplitude. The coefficients after factoring $T^{-d/2}$ are polynomials in $u$, identical to those from re-expanding (3) since they agree for all bounded real $u$. This proves (3) also in this case. Uniformity of the derivatives needed below follows on smaller sets by holomorphy.

If $g$ vanishes at $e$ to order $m$, normalize the real form of Section 1 to unit norm and put $\gamma=\ell(e')\ne0$. The degree-$m$ Taylor part of $b_\eta(y)$ in $(\eta,y)$ is a nonzero constant times $(\gamma\eta+\ell(y))^m$. In particular after $\eta=q/\sqrt T$ the two leading polynomials in (3) are constant multiples of
$$
     P_\pm(q)=\sum_{l=0}^{\lfloor m/2\rfloor}
        \frac{m!(\mp i/2)^l}{l!(m-2l)!}(\gamma q)^{m-2l}.           \tag{5}
$$
More precisely, after multiplication by $T^{(d+m)/2}$ the sum is
$$
        c e^{i(T+u)}P_+(q)+\bar c e^{-i(T+u)}P_-(q)+O(T^{-1/2})
                                                                    \tag{6}
$$
with $c\ne0$, uniformly for bounded complex $q,u$. This follows term by term from (4), taking $J$ large enough. The only possible common root of $P_+,P_-$ is zero, present and simple for odd $m$. Indeed they are the monic real Hermite polynomial in the variable $\gamma q$ with its roots rotated by $\pm\pi/4$. More explicitly if $H_m(x)=(-1)^m e^{x^2/2}(d/dx)^m e^{-x^2/2}$ then $P_+(q)=e^{im\pi/4}H_m(e^{-i\pi/4}\gamma q)$ and similarly for the other sign. Integration by parts gives orthogonality to lower degrees with positive Gaussian weight. Multiplying by the product of the real sign-changing factors shows that all $m$ roots are real and simple before rotation.

## 3. Following an escaping branch

Let $T$ run over the lengths of the real parts of the escaping sequence in the translated plane. In the coordinates $(r,\eta)=(T+u,\eta)$ the original points have bounded $u$ and $\eta\to0$. Indeed take the square root of the bilinear squared length with positive real part and use the local angle of the normalized vector near $e$. Pass to a subsequence on which $e^{iT}$ and all $e^{i\alpha_j T}$ converge. Use a disk $|u|<B$ large enough to contain the original $u$ values strictly inside with a fixed margin.

First, in a fixed sufficiently small angle disk, all the points of $X$ in these charts on compact subsets must have $\eta\to0$. To prove this, choose the disk so that $A_{\pm,0}$ have no zeros except possibly zero. At any limiting common zero with $\eta\ne0$ the limit of $T^{d/2}G$ is
$$
                   a(\eta)e^{iu}+b(\eta)e^{-iu}
$$
with both coefficients nonzero. Its derivative in $u$ is nonzero at the zero. Thus for large indices $G=0$ is a simple holomorphic graph in $\eta$ on a fixed small disk there, with $u$ bounded. This follows by the simple root theorem with a fixed contour and uniform convergence. If a point of $X$ occurs near the limit then $F$ vanishes along that whole local graph by holomorphic uniqueness. Choose one fixed complex $\eta$ there with nonzero imaginary part such that all
$$
                  -\Im(\alpha_j\cos\eta+\beta_j\sin\eta)
$$
are distinct. The exceptional real parts form a finite set locally by the distinct planar projections. The largest is positive by the opposite pairs. A single atomic exponential then dominates all others exponentially, while $H_f=O(T^{-d/2})$ by (3). This is impossible. The argument also applies at zero if $g(e)\ne0$, so we have a zero of finite positive order $m$ at $e$.

Fix a smaller angle disk about zero. For large indices there are no points of $X$ on its boundary over the closed $u$ disk, by the preceding argument (using (3) on slightly larger sets). Its part over the open $u$ disk projects onto the **entire** disk. The projection is closed relative to the disk by compactness of the angular closure. It is open by local analytic parametrization, since no branch can have $u$ constant. Such a branch would give a whole circle in the complex angle variable by the identity theorem for $F$ at fixed $r$, contradicted by the same dominant atom test. The projection is nonempty by the original sequence. We use this conclusion for each sufficiently large index, without selecting branches through crossings.

Write $\zeta=\lim e^{iT}$. Choose a real $u_0$ inside the disk where
$$
              Q(u,q)=c\zeta e^{iu}P_+(q)
                        +\bar c\bar\zeta e^{-iu}P_-(q)             \tag{7}
$$
has degree $m$ and simple roots in $q$. Such choices omit only a discrete set, since the leading coefficient and discriminant conditions are polynomial in $e^{2iu}$ after scaling, and $P_+$ itself has degree $m$ and simple roots. For $m=1$ only the leading coefficient matters. Over a small disk about $u_0$ all $G$ zeros in the angle disk near zero are accounted for by (6). Indeed the unscaled limiting equation from (3) has exactly order $m$ at $\eta=0$ there, by the same leading coefficient condition. A small fixed angular circle gives precisely $m$ roots by Rouché's theorem, uniformly on a smaller $u$ disk. Formula (6) supplies that many simple roots on the $q$ scale by taking disjoint small contours around the roots of (7). Any points of $X$ over $u_0$ are in the smaller angular circle for large indices.

It follows, passing to a subsequence, that there are holomorphic functions $q_T(u)\to q(u)$ on a fixed disk about $u_0$, where $Q(u,q(u))=0$, such that $F,G$ both vanish at
$$
                        (T+u)E(q_T(u)/\sqrt T).                   \tag{8}
$$
Here we used the presence of a point of $X$ above $u_0$ and simplicity on the selected branch, so that $F$ vanishes on the graph, not just at one point.

**Excluding a nonconstant $q$.** On an open subdisk take $\Im q$ of fixed nonzero sign. The two coordinates along $e,e'$ of (8) are respectively
$$
                T+u-q_T^2/2+o(1),\qquad \sqrt T q_T+o(1).
$$
Choose the group of $\beta_j$ maximizing $-\beta_j\Im q$ (the extreme is independent of $u$ on this subdisk). Divide by the common transverse exponential of that group, using the actual second coordinate. Its modulus is at least one by the opposite pairs, and all other groups are exponentially smaller on compact subsets. This includes the case of a single group with $\beta_j=0$, when nothing is divided out. The integral term goes to zero. In the limit we get on the subdisk
$$
                  \sum_{j\ {\rm in\ group}} c_j
                     \left(\lim e^{i\alpha_j T}\right)
                          e^{i\alpha_j(u-q(u)^2/2)}=0 .
$$
The longitudinal frequencies within this group are distinct, so $u-q(u)^2/2$ is constant by the open mapping theorem and independence of exponentials. This is impossible. In fact (7) then gives, for some constant $C$,
$$
            c\zeta e^{2iC+iq^2} P_+(q)+\bar c\bar\zeta P_-(q)=0
$$
on an open set in $q$, hence everywhere, although $e^{iq^2}$ is not rational. Thus $q$ is constant. It must be a common root of the two polynomials in (5), so $m$ is odd and $q=0$.

## 4. The only remaining branch is a straight line

In this case $q_T=O(T^{-1/2})$ on a smaller disk. This follows from the simple zero of the polynomial at zero: the leading polynomial in (6) vanishes there for **every** $e^{iT}$ and its derivative is bounded away from zero on the disk. Use Cartesian coordinates
$$
                         (T+u)e+y e' .                            \tag{9}
$$
After an analytic change of $u$ differing from the identity by $O(T^{-1})$ the same branch is $y=y_T(u)$ with $y_T$ bounded. Indeed the first coordinate in (8) has this estimate, also in first derivative on smaller disks by Cauchy's estimate, so it has the required inverse there.

Put $l=(m+1)/2$. By (3)–(4), uniformly on bounded sets of $y,u$,
$$
  T^{d/2+l}G((T+u)e+y e')\ \longrightarrow\
          (a_1 y+a_0)e^{iu}+(b_1 y+b_0)e^{-iu}.                   \tag{10}
$$
Here $a_1,b_1$ are nonzero, and $a_1e^{iu}+b_1e^{-iu}$ is nonzero near $u_0$. To verify this use $r=T+u+O(T^{-1})$ and $\eta=y/T+O(T^{-2})$. The angular coefficient of order $j<l$ vanishes to order at least $m-2j$. For $j=l-1$ its leading term is linear with nonzero coefficient by (5), giving precisely the simple-root derivative from (7). For $j=l$ only the constant remains. Smaller $j$ give zero in the limit. Convergence also holds in the $y$ derivative.

Consequently $y_T(u)$ tends to
$$
                   Y(u)=-\frac{a_0e^{iu}+b_0e^{-iu}}
                                    {a_1e^{iu}+b_1e^{-iu}} .
$$
The function $Y$ is real for real $u$ near $u_0$ by reality of (10). Along the branch the limiting atomic equation is
$$
            \sum_j C_j e^{i\alpha_j u+i\beta_j Y(u)}=0,\qquad
                        C_j=c_j\lim e^{i\alpha_j T}\ne0 .           \tag{11}
$$
If $Y$ is nonconstant it has a simple pole at a finite complex $u$ since $a_1b_1\ne0$. Continue (11) to a punctured neighborhood of that pole. Group by $\beta_j$ and approach on a path where $\Im Y$ goes to positive infinity as the reciprocal distance. After dividing by the dominant transverse exponential, the coefficient of the smallest $\beta_j$ must vanish to infinite order. This coefficient is a nonzero finite sum of exponentials with distinct longitudinal frequencies. This contradiction forces $Y=y_*$ constant and real.

Now group (11) by $\alpha_j$. The **original** atomic part $P=F-H_f$ vanishes identically along $y=y_*$, since the limiting phase in $C_j$ is the same within each group. Each group must consist of exactly two members: there is no singleton, and three would be collinear in projection. The two $\beta_j$ in each group are different. Hence the transverse derivative of $P$ at $y_*$ in (9) converges to a nonzero exponential sum
$$
                      D(u)=\sum_\alpha D_\alpha e^{i\alpha u},
                           \qquad -1<\alpha<1 .                   \tag{12}
$$
Indeed the two terms in each group cancel at $y_*$ but have different derivative multipliers. At $\alpha=\pm1$ there could only have been a single unit direction.

We will use that the restriction to $y=y_*$ of any $H$ with analytic density is either identically zero or has a leading term of the form
$$
 H((T+u)e+y_*e')=
 T^{-d/2-j}\big(C_+ e^{iu}+C_- e^{-iu}+o(1)\big),\quad j\ge0,      \tag{13}
$$
with at least one coefficient nonzero on our phase subsequence. Here the constants include the limits of $e^{\pm iT}$. For this, absorb $y_*e'$ into the density and slice the sphere by $v=\theta\cdot e$. The one-dimensional integrand apart from the exponential is
$(1-v^2)^{d/2-1} b(v)$, where $b$ is real analytic on the closed interval. At an endpoint, integration over the transverse unit sphere kills odd powers of $\sqrt{1-v^2}$ in the convergent expansion, also for the two-point sphere in dimension two. If $b$ is not zero identically it has finite endpoint orders. The endpoint of order $j$ contributes a nonzero multiple of $T^{-d/2-j}e^{\pm i(T+u)}$. This follows also from (4): the angular average of the amplitude in the Gaussian coordinates starts with a nonzero multiple of $|y|^{2j}$, and its $j$-fold Laplacian at zero is nonzero. Take the lower of the two orders.

If $G$ vanishes identically along $y=y_*$, simplicity in (10) makes the branch exactly this line for large indices. This contradicts its selection from $X$. Otherwise (10) gives a zero limit at $y_*$, so (13) for $G$ has $j>l$. Subtracting the two values of $G$ and integrating its transverse derivative between them gives
$$
    T^{j-l}(y_T-y_*)\ \longrightarrow\
              -\frac{C_+e^{iu}+C_-e^{-iu}}{a_1e^{iu}+b_1e^{-iu}} .
                                                                    \tag{14}
$$
Use this in $F=0$. The atomic part has first variation (12) with bounded second derivative, and the transverse derivative of $H_f$ is $O(T^{-d/2})$ by (3) applied to its differentiated density. If $H_f$ vanishes identically on the line, or (13) for it has different decay power from $j-l$, the leading nonzero term cannot cancel as an identity on the disk. For equal powers we would have
$$
        D(u)(C_+e^{iu}+C_-e^{-iu})=
                (L_+e^{iu}+L_-e^{-iu})(a_1e^{iu}+b_1e^{-iu})
$$
for constants $L_\pm$. The left side is a nonzero sum with frequencies in $(-2,0)\cup(0,2)$ by (12). The right side has only $-2,0,2$. This is impossible. The contradiction proves the patch assertion.

## 5. A boundary that may be rough

Suppose $F,G$ as in Section 1 vanish on the boundary of a nonempty bounded open set $C$. We show why the patch assertion suffices even without a boundary chart.

The critical zeros of the nonzero real analytic solution $F$ are covered by countably many smooth submanifolds of codimension two. Indeed at a zero of order $m\ge2$ the leading homogeneous polynomial is harmonic by the Helmholtz equation. The gradients of the order-$(m-1)$ derivatives span at least two dimensions: otherwise, as in Section 1, that polynomial would be the power of a real linear form, impossible for a nonzero harmonic polynomial of that degree. Apply the implicit function theorem, working separately at each order. At regular zeros use analytic graph patches. If $G$ does not vanish identically on a connected graph patch, its zeros there likewise lie in countably many submanifolds of dimension at most $n-2$, by taking a derivative of order one less than the vanishing order in the graph coordinates. Otherwise the patch lies in a hyperplane by what we have proved, and $G$ vanishes on the whole hyperplane by analyticity.

All real hyperplanes on which $G$ vanishes pass through a single point $o$. In fact odd reflection preserves $G$ across any such plane in the sense $G\circ R=-G$, by analytic Cauchy uniqueness with zero trace and equal normal derivatives for $G$ and $-G\circ R$. The function $|G|$ tends uniformly to zero at infinity by (3) on finitely many angular charts, or the same sphere integration in real directions. Its nonzero maximum set is compact, and the center of its smallest enclosing ball is fixed by every such reflection. The center exists by compactness and is unique by the squared-distance identity at the midpoint of two proposed centers.

Consequently the radial projection of $\partial C\setminus\{o\}$ onto the sphere about $o$ is covered by countably many sets of empty interior that can be taken compact: use the great spheres of the planar patches and countably many compact coordinate pieces away from $o$ for the lower dimensional sets. The countability of the patches follows by using a countable atlas of the regular zero set. But the directions meeting an open ball inside $C$ away from $o$ contain an open set, and each such ray must exit $C$ at a positive radius. This contradicts the Baire theorem and proves Theorem 1.

## 6. Consequences for two measured waves

For Theorem 2 take the notation of [the fixed-region proof](entire-gap-solutions-and-unrestricted-arrays.md). For each experiment the four real total fields span a four-dimensional subspace of the real Dirichlet eigenspace on $C$, by continuation and the zero traces. By [the measured-pattern argument](four-measured-patterns-and-entire-fields.md) their intersection with the space of entire extensions has dimension at most one. This proves the assertion for $h-t<3$. For $h-t=3$ there is exactly one real line of entire extensions. Every nonzero field on it has form
$$
 H_\mu+H_v,\qquad \mu=q+Jq\ne0,\qquad
 q=A\delta_a+B\delta_b,\qquad v=c_k F_D q=Jv ,
$$
where $a,b$ are the prescribed directions, $J$ conjugates and reverses directions, $F_D$ is the far-field operator and $c_k$ is the normalization in that argument. Here $H_\mu$ denotes the plane sum for the indicated measure, and $v$ is an analytic density. The field vanishes pointwise on $\partial C$ and $\partial D$.

All such atomic supports lie in one finite set: choose a basis of the subspace of the gap eigenspace admitting extensions of the displayed general type with arbitrary finite atomic support and analytic density. The Fourier representation is unique, so the union of the basis supports suffices. For each choice of at most two unoriented lines from that set, the possible atomic vectors are proportional by [cancellation on independent lines](cancellation-on-independent-lines.md). Its use for a bounded open $C$ with pointwise zeros on the boundary is justified in Section 3 of the fixed-region proof. With the real symmetry the proportionality factor is real.

Normalize each possible atomic vector once. Two different corrections for it would have a **nonzero analytic-density difference** vanishing on $\partial C$, while the first field has nonzero atomic part and vanishes there. This is excluded by Theorem 1. There are consequently only finitely many fields up to real scale. This supplies the exact step where Section 3 of the fixed-region proof previously used the absence of all decaying entire extensions.

For completeness, for nonopposite incidences choose the orientation on each line present. This determines the incident combination $q$ and its far field $v/c_k$. The finite lists for [a fixed two-plane sum](one-equal-amplitude-measurement.md) or [a single plane wave](../scratchpad/finitely-many.md) give only finitely many $D$. For each $D$ there are at most $h$ directions with the required traces on $C$, by independence of the complex total fields for distinct directions there. This also handles an incident wave absent from $q$.

For opposite incidences the atomic support fixes the axis. The enclosure argument of Sections 1–2 of the fixed-region proof applies without further hypotheses. In this case it is particularly direct: after normalizing the atomic part there are only finitely many possible patterns of the combinations. Realize each by one outgoing correction outside a common ball. At a far supporting point with normal not parallel to the axis, the incident sum and its tangential derivative must both be small by decay of that correction and Rellich uniqueness on the supporting half-space. The two-by-two system for the two plane terms is invertible there, contradicting the fixed nonzero atomic normalization. A basis of normals and its negatives gives one enclosing ball. In it $D$ is determined by the nodal domains of the chosen entire field contained in $D$. Each such domain has a positive volume lower bound by the Dirichlet eigenfunction identity and Faber–Krahn. There are finitely many contained in the ball. Every domain meeting the open material lies in it since the boundary has zero trace, and taking the interior of the closure of the chosen union recovers the regular open material. Finally the single-wave finite list gives the assertion for competitors.

**What worked.** On an escaping common complex curve a small complex change of angle separates the finitely many plane waves. The analytic density can instead be rotated in the integral. At a zero of that density one must examine two smaller scales. The first produces the two rotated Hermite polynomials. At the second the only possible nonlinear displacement would have incompatible longitudinal frequencies.

**Limit.** The angular densities must be analytic for this proof. Theorem 2 fixes the region $C$ and assumes $h-t\le3$. The argument does not exclude a pair whose four independent total fields have no entire linear combination, or prove that a finite list contains a single obstacle.

[Checks](check_incompatible_fields.py) verify the local polynomials, the two scales in a family of examples, and the final frequency separation. They do not substitute for the analytic continuation proof.
