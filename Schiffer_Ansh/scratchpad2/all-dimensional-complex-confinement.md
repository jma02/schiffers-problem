# Pointwise complex confinement without a dimension or component restriction

Fix any bounded nonempty one-sided $C^2$ sound-soft solid $K\subset\mathbb R^n$ with connected exterior, $n\ge2$, $k>0$ and one prescribed traveling plane of direction $d$. Let $U=e^{ik d\cdot X}+W$, $U^*=e^{-ik d\cdot X}+W^*$ be the joint continuations from the physical exterior in the complement of the source quadrics $(X-y)^2=0$, $y\in\Sigma=\partial K$. The squares and dots are bilinear, the norm Hermitian.

**Theorem.** There is a finite $C$ depending on the fixed obstacle and incident wave such that
\[
                   |X\cdot X|\le C(1+\|X\|)
\]
at every point on the complex hypersurface part of the simultaneous zeros of $U,U^*$. The estimate is uniform over all continuations, including independent and unbounded relative log shifts on disconnected walls. It makes no assumption that the points lie on a single continuing component or that the limiting direction pairs nontrivially with $d$.

The [odd](uniform-odd-complex-confinement.md) and [connected even](uniform-even-complex-confinement.md) results additionally locate the limiting second ratios in a filled planar projection. Here we prove the size estimate directly. The two ideas are compactness for finite-parameter analytic families at ordinary angular directions, and a subharmonic envelope over a large companion coordinate.

## 1. Comparable radial and spatial sizes

We exclude every sequence of joint hypersurface germs with $X=r\theta$, $|r|\to\infty$, $\theta^2=1$, $\theta$ in a compact angular chart. This includes every non-null limiting projective direction. Select a limiting angle. The sign of $r$ may be reversed along with $\theta$ to put $\Re r\ge0$. We treat $\Im r\ge0$ and interchange the signs below it.

Use §1 of the [complex infinity proof](complex-infinity-all-dimensions.md) with $a=(n-1)/2$. Each physical source component has one determination relative to the direct root $r(1-2\theta\cdot y/r+y^2/r^2)^{1/2}$. In odd dimension there are finitely many choices and the fixed-determination proof there already works for a sequence of separate germs. In even dimension let $m_j$ be the additional half-turn numbers of the different source components. Remove any source component whose isolated outgoing layer vanishes in the exterior, since the zero germ continues as zero, as does its reflected conjugate. The remaining outgoing amplitudes are linearly independent. Indeed a relation makes the corresponding sum vanish in the exterior by Rellich. Each term with nonzero coefficient extends through its own solid by the other terms and becomes an entire outgoing solution, a contradiction. This uses the connected exterior and positive separation of distinct components. It also proves independence for the reflected layers. At least one component remains by nonvanishing of the incident trace.

Put $N=1+\max_j |m_j|$. For bounded $N$ apply the fixed-determination argument. Otherwise take a subsequence with $N\to\infty$ and $m_j/N$ converging for every $j$. In the two expansions
\[
  \frac{r^a W}{N}=e^{-ikr}A+e^{ikr}B,\qquad
  \frac{r^a W^*}{N}=e^{-ikr}C+e^{ikr}D                              \tag{1}
\]
the coefficients have limiting leading angular functions $A_0,B_0,C_0,D_0$ as $|r|\to\infty$ and the normalized multipliers converge. Both growing leading functions $A_0,C_0$ are nonzero as analytic functions. Indeed the limiting normalized half-turn coefficients for either growing sign are, up to fixed nonzero factors, the same nonzero vector of normalized shifts, and the direct angular Fourier integrals are independent by the preceding argument. Their independence on the open complex angular chart follows by continuation on the connected quadric. The same is true for the decaying leading functions.

If $\Im r\to\infty$, the exact product equation $WW^*=1$ implies that $r^{2a} e^{2ikr}/N^2$ has a finite limit after selection. If it is zero, the angular line and transition-disk argument in §1 of the general proof applies unchanged. In that argument the shift vector is held fixed for each individual continuation, the terminal real scale is chosen much larger than $N$, and only nonvanishing of $A_0 C_0$ as a function and a uniform $O(1/|r|)$ normalized expansion were used. If the limit is nonzero, the same translated radial graph argument there applies as well. Indeed $N e^{k\Im r}/|r|^a$ is bounded, $\arg r\to0$, and both incident moduli are bounded on the graph. This would make $d\cdot\theta$ real on an angular ball. The lower half-sector uses the opposite signs. It remains to exclude bounded imaginary parts for unbounded $N$.

## 2. Compactness of analytic angular families

We record a local elementary observation. Let $f(z,p)$ be holomorphic near $(z_0,p_0)$ in finitely many complex variables, with $p_j\to p_0$ and $f(\cdot,p_j)$ not identically zero. On a smaller ball there are nonzero scalars $c_j$ such that a subsequence of $f(\cdot,p_j)/c_j$ converges locally uniformly to a holomorphic function not identically zero.

For the proof expand $f=\sum_\alpha a_\alpha(p)(z-z_0)^\alpha$. In the convergent power series ring of $p$ at $p_0$, the coefficients generate an ideal with finitely many generators chosen among them, say $a_1,\dots,a_l$. There is a joint holomorphic representation $f=\sum a_i f_i(z,p)$. Indeed modulo the extended ideal in the joint local ring every Taylor truncation in $z$ is zero, so the class belongs to every power of the ideal of $z-z_0$. Krull intersection in the Noetherian local quotient gives zero. Take $c_j=\max_i|a_i(p_j)|$ and pass to limits of the finitely many normalized coefficients. One fixed Taylor coefficient of the normalized function has modulus one after selection, proving nontriviality.

In particular for a monic quadratic with such holomorphic coefficients, either along a subsequence the discriminant vanishes identically as a function of $z$, or on a smaller open ball its two roots are holomorphic functions of $z$ and finitely many new parameters tending to finite limits. Apply the representation to the discriminant, writing it as $c_j\sum \rho_{ij} f_i(z,p_j)$. Work on a smaller ball where the limiting sum is nonzero and take a holomorphic square root of that sum with parameters $(p,\rho)$, adding $\sqrt{c_j}$ as a scalar parameter. This proves the assertion even for a double limiting root.

## 3. Bounded imaginary parts with arbitrary relative shifts

Write $r=R+h$, $R=\Re r\to\infty$, $h$ bounded, and pass to a limit $h_0$ of the starting values. Here (1) and the product imply $R^a/N=O(1)$. The exact functions
\[
         f=r^a W/N,\qquad g=r^a W^*/N,\qquad
         P=fg-(1+h/R)^{2a}(R^a/N)^2
\]
are locally holomorphic families of $h,\theta$ and **finitely many bounded parameters** near their limiting values. To see this use the direct transfer of [§1 of the even proof](even-null-infinity.md) from the real radius $R$ to each source root $r_y$. The displacement $r_y-R$ is holomorphic in $(1/R,h,\theta)$ through $1/R=0$, uniformly for compact source points, and bounded on bounded $h$-disks. The radial system has bounded analytic matrix on the segments in these parameters. The integral series therefore depends holomorphically on them. The remaining parameters are the four entries of the normalized Hankel matrix $G(R)$ in that proof, $1/N$, the finitely many $m_j/N$, and $R^a/N$. All are bounded by the real Hankel estimates or the normalization. This uses no convergence of a formal Hankel expansion.

The limiting equation is
\[
 P_0(h,\theta)=
    (e^{-ikh}A_1(\theta)+e^{ikh}B_1(\theta))
    (e^{-ikh}C_1(\theta)+e^{ikh}D_1(\theta))-\ell^2 ,
\]
where $\ell=\lim R^a/N$ and the constant limiting phases $e^{\pm ikR}$ have been absorbed into the leading functions. In particular $A_1C_1$ is not identically zero.

Suppose first $P_0(\cdot,\theta_0)$ is not identically zero at the limiting angle. Its root at $h_0$ has order at most two by the quadratic in $e^{2ikh}$. Weierstrass preparation with the full parameter family gives a monic polynomial of degree one or two over a fixed angular ball. At each index the joint hypersurface projects onto an open subset there and the product of $U$ over these roots is identically zero by the symmetric-function identity. Thus after the restriction and parameter selection of §2 one of the holomorphic root graphs satisfies $U=U^*=0$ throughout a smaller fixed ball. Use the same choice of graph along a subsequence. The exact restriction of $f$ is another holomorphic family of finitely many parameters on this ball. It is nowhere zero there by the product. The observation in §2 gives a scalar normalization with nonzero holomorphic limit. Ratios of its values at two points off the limiting zeros therefore have finite nonzero limits.

On the other hand the identity on the graph is
\[
          f(\theta)=-(R+h(\theta))^a
                    \exp\big(ik(R+h(\theta))d\cdot\theta\big)/N .
\]
Choose two such angles with different imaginary parts of $d\cdot\theta$. Their modulus ratio tends to zero or infinity since $h$ is uniformly bounded, a contradiction.

Finally the set of angles where $P_0(\cdot,\theta)$ vanishes identically is proper analytic. If $\theta_0$ belongs to it, choose an angular line through $\theta_0$ meeting this set discretely and a small closed line disk isolating that point. Use parallel disks through the sequence of angles. For every fixed $K>|h_0|+1$ there are no joint hypersurface points on the angular circumference for $|h|\le K$ at all sufficiently late indices. Otherwise compactness gives the case just excluded, with the same limiting parameters. Slice the joint hypersurface by fixing the other $n-2$ angular coordinates. Its positive-dimensional part through the starting point projects properly and finitely over $|h|<K$, by the angular circumference exclusion and compactness of the fibers. Thus it covers this disk. Choose points over $h=iK/2$ and take $K\to\infty$ diagonally with $R\gg K$. Now $\Im r\to\infty$ and $|r|^{2a}e^{-2k\Im r}/N^2\to0$, already excluded in §1. This proves the non-null sequence exclusion in every dimension and on arbitrary determinations.

## 4. An envelope at an imbalanced end

Suppose $X_j/\lambda_j\to h\ne0$, $|\lambda_j|\to\infty$, and $|X_j^2/\lambda_j|\to\infty$. The preceding result gives $h^2=0$. For now assume $d\cdot h\ne0$ and normalize instead by $\xi=d\cdot X$. Locally write
\[
         q=X^2/\xi,\qquad Y=X/\xi=F(q/\xi,\beta),\qquad
          d\cdot Y=1,\quad Y^2=q/\xi ,
\]
using the rank of the two equations at the limiting null direction. Work on
\[
                   |\xi|>A|q|,\qquad |q|>R
\]
times a smaller companion ball. Take $A$ large and then $R$ large. In this product
\[
           S_y=(X-y)^2=\xi q(1-2Y\cdot y/q+y^2/(\xi q))
\]
has the factor in parentheses uniformly near one. There is no joint point on $|\xi|=A|q|$ for $|q|\ge R$ by §§1–3: otherwise a subsequence has a non-null limiting direction. Here the non-null conclusion concerns precisely the same accessible determinations, and also holds for arbitrary determinations of the active layers.

In even dimension record one log $L_j$ of $\xi q$ for each active component, using the direct small log for the parenthetical factor. Take the discrete log cover of this product given by the $L_j$, keeping all the determinations from the physical continuation. These form a union of sheets continued over the product. In odd dimension one has only finitely many sign choices. In either case the common hypersurface part is locally closed analytic, by local decomposition of the two zeros. At joint points,
\[
       |\Im \xi|\le C\left(1+\sqrt{|\xi q|}
                            +\log(2+\textstyle\sum_j |L_j|)\right).     \tag{2}
\]
This follows by the reciprocal incident bound and the integer-order kernel series with its linear logarithm term, or by the half-integer formulas omitting the log sum.

On this cover consider the pluriharmonic function
\[
               H=\Re\left(\xi^2+\sum_j\sqrt{1+L_j}\right),
\]
with principal roots since $\Re L_j>0$. In odd dimension omit the sum. Then $H\ge c|\xi|^2$ at all joint points in the product for suitable $A,R$. In fact if $|\Im\xi|\le|\xi|/3$ the quadratic suffices. Otherwise (2) with $A$ sufficiently large forces some $|L_j|\ge\exp(c_1|\xi|)$, and the positive real part of its square root dominates the possible loss from $\Re\xi^2$. The constants in (2) are uniform as $A,R$ are increased. On compact $q$ ranges an upper bound for $H$ therefore bounds $|\xi|$ and then every $|L_j|$.

Fix $\beta$ and intersect the hypersurface part with this slice. At each point the intersection has dimension at least one. It has discrete fibers over $q$, since an open vertical piece at fixed $q$ would continue to an imaginary $\xi$ ray with fixed turns and violate (2) for large $|\xi|$. Define on $|q|>R$
\[
          u(q)=\sup\{-H:\text{points of the lifted slice above }q\},
                    \qquad \sup\varnothing=-\infty .
\]
Bounded-height compactness and the excluded side show that $u$ is upper semicontinuous and the supremum is attained whenever finite. This assertion uses the log cover rather than a universal cover with redundant path histories. On compact preimages satisfying the height bound there are only finitely many determinations. At a maximizing point a local analytic curve projects nonconstantly and finitely over $q$ in a sufficiently small chart. Average $-H$ over this branch with its local multiplicity. In a normalization coordinate $q-q_0=t^l$, averaging over the $l$ roots of the parameter gives a harmonic function equal to $u$ at the center and at most $u$ nearby. Thus the local submean inequality holds, also trivially at $-\infty$ values.

A nontrivial such subharmonic function cannot satisfy $u(q)\le-c A^2|q|^2$ throughout the exterior of a disk. Its circular maxima are convex in $\log |q|$ by the maximum principle on annuli and hence bounded below by an affine function on a tail. This contradiction excludes every point of the proposed slice. In particular it excludes the entire sequence.

## 5. Perpendicular directions

If $d\cdot h=0$, choose a real unit vector $e$ with $e\cdot h\ne0$ and normalize by $\xi=e\cdot X$. Use $s^2=\xi^2/X^2$, $v=\xi/X^2$, so $|s|\to\infty$, $v\to0$ and $\xi=s^2/v$. On the hyperplane $e\cdot Y=1$ complete $Y^2=s^{-2}$ and $\eta=d\cdot Y$ by coordinates $\beta'$ near the limiting direction. The rank follows because a nonzero null vector perpendicular to $d$ cannot lie in the complex span of $d,e$ with $e\cdot Y=1$.

For a fixed small $\epsilon>0$ no joint point can have $|\eta|=\epsilon$ in this chart when $|s|$ is sufficiently large and $|v|$ sufficiently small, by compactness and §4 applied to a subsequence. At any proposed sequence point freeze $s,\beta'$ and take an open punctured $v$-sector through its value extending down to zero. For $|\eta|<\epsilon$ the normalized source squares are uniformly near one after division by $X^2=s^2/v^2$. On this sector times the $\eta$ disk the chosen determination therefore continues without ambiguity. The joint hypersurface part has a positive-dimensional intersection with this slice at the starting point. It projects properly and finitely over the sector by absence of any side exit on $|\eta|=\epsilon$ and compactness of the analytic fibers in a disk. It must cover the sector. Letting $v\to0$ at this fixed $s$ gives an escaping subsequence with a non-null limiting direction, of normalized square $s^{-2}\ne0$. This contradicts §§1–3.

Taking a convergent subsequence on the Hermitian unit sphere now proves the theorem. This bound concerns joint hypersurface germs, and is silent about isolated zeros or lower-dimensional common zero sets. In particular it does not rule out a second real wall with bounded complex continuation.
