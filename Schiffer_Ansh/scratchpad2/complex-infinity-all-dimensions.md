# Restrictions at complex infinity for an arbitrary sound-soft obstacle in every dimension

Let $K\subset\mathbb R^n$, $n\ge2$, be a bounded nonempty one-sided $C^2$ sound-soft solid with connected exterior. Fix $k>0$ and a real unit incidence $d$. Let $\Sigma=\partial K$. Products of complex vectors below are bilinear. Complexify the physical total and its reflected conjugate together,
\[
 U(X)=e^{ikd\cdot X}+W(X),\qquad U^*(X)=\overline{U(\bar X)}
       =e^{-ikd\cdot X}+W^*(X).
\]
Use the universal cover of the component containing the physical exterior in
\[
 \mathcal O=\{X\in\mathbb C^n:(X-y)^2\ne0\text{ for every }y\in\Sigma\}.
\]
Consider a continuous path on the **hypersurface part** of the common zero set. Assume that for scalars $\lambda$ along the path,
\[
              |\lambda|\longrightarrow\infty,\qquad X/\lambda\longrightarrow h\ne0 .
\]

**Theorem.** The following conditions are necessary.

1. $h\cdot h=0$.
2. If $d\cdot h\ne0$ and $X\cdot X/\lambda\to c\in\mathbb C$, then $c\in (2h\cdot\Sigma)\setminus(2h\cdot K^\circ)$.

In particular, an end $X=\lambda h+p+o(1)$ with $d\cdot h\ne0$ requires the affine space $h\cdot(y-p)=0$ to meet the source wall. It has real codimension two because the real and imaginary parts of a nonzero null vector are orthogonal and equally long.

The germ of any exposed real analytic rival wall in the true exterior on the unbounded common fluid side gives such a joint hypersurface by Rellich uniqueness and complexification. The theorem applies on continuation from that germ, without an assumption about finite branching. The existence of a path to infinity inside the permitted domain is an additional question. The first assertion concerns even directions with $d\cdot h=0$. The second extends the [planar finite-characteristic theorem](unrestricted-positivity.md).

## 1. A nonisotropic end cannot occur

Assume $h^2\ne0$. Write $X=r\theta$ with $r^2=X^2$, $\theta^2=1$. A continuous choice on a tail gives $\theta\to\theta_0$ in the smooth complex unit quadric. In fact it suffices for this part that $|X^2|/\|X\|^2$ stay bounded below by a positive constant on a tail. Then choose a continuous square root on that path and pass to convergent angular subsequences at the steps below. The angular vectors stay in a compact set, so the small logarithms of all normalized distance squares stay on their direct branches. One can choose $r$ continuously using a fixed linear coordinate nonzero on $h$ and a local square root of the normalized quadratic form. Write $a=(n-1)/2$. We give the details since the argument needs to handle arbitrary lifted arguments of $r$ and more than one complex angle.

On a small angular ball about $\theta_0$ and at large $|r|$ all source distances have direct roots
\[
      r(1-2\theta\cdot y/r+y^2/r^2)^{1/2}
                  =r-\theta\cdot y+O(1/r)
\]
with the parenthetical root near one. The physical scattered field is a sum of single layers with the physical conormal densities, up to the common orientation sign. The kernel is $(i/4)(k/(2\pi s))^\nu H_\nu^{(1)}(ks)$, $\nu=(n-2)/2$, $s$ the source distance. The conjugate uses the incoming kernel. On continued sheets use the two signs of the Hankel expansion in $|\arg r|\le 3\pi/4$. This sector suffices by changing $(r,\theta)$ to $(-r,-\theta)$ and reversing the imaginary half-plane when necessary.

For specificity take $\Im r\ge0$. On a given determination the exact expansions can be written
\[
 W=N r^{-a}(e^{-ikr}A+e^{ikr}B),\qquad
 W^*=N r^{-a}(e^{-ikr}C+e^{ikr}D).                         \tag{1}
\]
Each coefficient is holomorphic, uniformly bounded and equal to its leading angular function plus $O(1/|r|)$ on the smaller charts and sectors in use. This follows by factoring the indicated signs out of the exact Hankel kernels before integrating. The leading functions are constant multiples of Fourier integrals of the component densities at $\pm k\theta$. In odd dimension continuation of the half-integer kernel in the distance squared only interchanges the two radial signs up to constants. Take $N=1$. In even dimension, a half-turn of the distance adds a multiple of $s^{-\nu}J_\nu(ks)$ to the kernel. Indeed the logarithmic part of $Y_\nu(ks)$ is $(2/\pi)J_\nu(ks)\log s$, with the remaining powers single valued after the factor $s^{-\nu}$. A full turn of $r$ thus adds the same nonzero multiple of the regular kernel on every component, with the appropriate conjugate sign for $W^*$. For a fixed initial access there are fixed component offsets and an integer $m$ of extra turns, so use $N=1+|m|$. The errors are uniform after this normalization. See the [Hankel expansions](https://dlmf.nist.gov/10.17) and the [planar transition argument](no-singular-characteristic-mass.md).

If either growing leading function on a fixed determination vanishes identically on the angular chart, the corresponding radial sign is absent exactly. In fact its free angular amplitude vanishes on the connected complex quadric by analytic continuation, hence on the real sphere. The corresponding sum of direct outgoing or incoming layers vanishes in the far exterior by Rellich, hence on the chart by continuation at large radius. The product $WW^*$ is then $O(|r|^{-2a})$ on this fixed determination in the upper half-sector. This is impossible at joint zeros, where the product is one. On sequences with $|m|\to\infty$ of fixed sign both normalized growing amplitudes have nonzero limits as angular functions. Each is a nonzero multiple of a physical full-column amplitude, possibly conjugated or evaluated at the opposite angle. A zero column would force the incident plane to vanish on the true wall. These observations apply with the growing and decaying signs exchanged in the lower half-plane.

### A transition in the product equation

Here is the needed exclusion for any sequence of points of common hypersurface germs in the upper sector, $|\arg r|\le\pi/2$, $|r|\to\infty$, $\theta\to\theta_0$. After a subsequence, keep the determination fixed or take $|m|\to\infty$ with a fixed sign. Write $G$ for the product of the limiting growing amplitudes, which is not identically zero by the preceding argument. We first exclude
\[
                    |r|^{2a}e^{-2k\Im r}/N^2\to0 .                 \tag{2}
\]
In the applications below $\Im r\to\infty$. The product equation is
\[
              (A+e^{2ikr}B)(C+e^{2ikr}D)
                       =r^{2a}e^{2ikr}/N^2.                         \tag{3}
\]
Thus $G(\theta_0)=0$. In a local angular coordinate chart take a complex line through $\theta_0$ on which $G$ and $d\cdot\theta$ are both nonconstant. This is possible by avoiding the zero cones of their first nonconstant Taylor terms. The linear function $d\cdot\theta$ is nonconstant on every open patch of the quadric. Use parallel lines through the sequence points, with a common line coordinate $s$ centered at each of those points. On a sufficiently small fixed $s$-disk the limiting $G$ has only its central zero, and has modulus at least $b>0$ on the circumference.

For the $j$th starting radius continue (3) in $r$ to a disk of radius one centered at
\[
         L_j+i y_j,\qquad y_j=(2k)^{-1}\log(L_j^{2a}/N_j^2)+C_0 ,
\]
where $L_j$ can be arbitrarily large compared with the starting radius and $N_j$, with $y_j\to\infty$ and $y_j/L_j\to0$. Choose $C_0$ large. To see the continuation domain, move first vertically upwards to height $L_j$, then horizontally to real part $L_j$, then vertically down to $y_j$. On the first leg $|r|^{2a}e^{-2k\Im r}$ decreases for large initial $|r|$. The middle leg is exponentially small after normalization, and the last leg including the final disk has normalized modulus below $b/4$. The path remains in the Hankel sector. A connected open tube with the same strict inequalities suffices. On it $e^{2ikr}=o(1)$ uniformly. Rouché's theorem gives a proper finite family of roots in the $s$-disk.

At least one root at every radius in this tube satisfies both incident equations. Indeed the slice of a joint hypersurface by these $n-2$ angular constraints has dimension at least one at the starting point. It cannot be vertical by the finite root count. The product of $U$ over the roots of (3), with multiplicities, is holomorphic in $r$ and vanishes on an open set, hence everywhere. This uses only local symmetric functions or Weierstrass preparation. At any root with $U=0$, (3) gives $U^*=0$ as well.

Translate the terminal disk by writing $r=L_j+i y_j+\zeta$. After selection the limiting equation is
\[
                    G(\theta(s))=\gamma e^{2ik\zeta},
                     \qquad |\gamma|=e^{-2k C_0}>0.
\]
On a smaller open disk the roots are simple, by avoiding critical values, and the holomorphic branches converge there. Retain a branch satisfying both zero identities throughout that disk, using the zero product and passing to a subsequence. Equation (1) bounds both incident moduli there by a fixed constant. Since $r/L_j\to1$, the limiting $d\cdot\theta(s(\zeta))$ is real and hence constant. This contradicts the nonconstant branch and the choice of the line. This proves the exclusion.

### Completion of the nonisotropic case

In odd dimension only finitely many signs occur. In even dimension an unbounded lifted argument of $r$ would give crossings of the positive imaginary ray with $|m|\to\infty$ and $|r|\to\infty$. These satisfy (2), already excluded. On bounded determinations take a sequence with $|\arg r|\le\pi/2$ after the possible sign change, again treating the upper half-plane first. At zeros (1) forces $\Im r\to\infty$. The modulus on the left of (2) stays bounded by (3). If it tends to zero on a subsequence the preceding exclusion applies. Otherwise on a subsequence $r_j^{2a} e^{2ikr_j}/N_j^2\to\gamma\ne0$ and $G(\theta_0)=\gamma$.

Translate $r=r_j+\zeta$ with bounded $\zeta$. The limiting equation $G(\theta)=\gamma e^{2ik\zeta}$ is simple in $\zeta$ at $(\theta_0,0)$. Therefore (3) is a single graph over a fixed smaller angular ball near the given points. The joint hypersurface germ has the full dimension of this graph, so both identities hold on the graph. Both incident moduli are uniformly bounded by (1), because $N_j e^{k\Im r_j}/|r_j|^a$ is bounded. Since the argument of $r_j$ tends to zero, $d\cdot\theta$ must be real on the whole ball, a contradiction. For $\Im r\le0$ the same arguments use $-i$ in place of $i$ in the growing-sign factorization and the transition at $L_j-i y_j$. This finishes the first assertion.

## 2. Coordinates for a null direction

Suppose $h^2=0$, $d\cdot h\ne0$, $X^2/\lambda\to c$, and $c\notin 2h\cdot\Sigma$. After a real orthogonal change use $z=X_1+iX_2$ with $z(h)\ne0$. Put $\beta=X'/z$, $X'=(X_3,\ldots,X_n)$, $q=X^2/z$, $b=(q,\beta)$, and
\[
 v=(1/2,i/2,0),\quad H(\beta)=((1-\beta^2)/2,(1+\beta^2)/(2i),\beta),
 \qquad \xi=z\,d\cdot H(\beta).
\]
Here $H^2=v^2=0$, $2H\cdot v=1$, $X=zH+qv$. These coordinates are locally invertible on the tail since $d\cdot H\to d\cdot h/z(h)\ne0$. We have $b\to b_*$, $|\xi|\to\infty$ and
\[
      d\cdot X=\xi+q\,d\cdot v,\qquad
      S_y=(X-y)^2=\xi\frac{q-2H\cdot y}{d\cdot H}+y^2-2qv\cdot y .
\]
By the assumption on $c$, the coefficient of $\xi$ is bounded above and away from zero uniformly for $y\in\Sigma$ and $b$ in a small ball $B$ about $b_*$. Thus $\{|\xi|>C\}\times B$ lies in the continuation region, and an initial access furnishes all the chosen kernel germs there. For $n=2$ omit $\beta$ throughout.

On the log cover of this product $\log S_y=\log\xi+\ell_y(b)+O(1/\xi)$. The initial logarithms are continuous and uniformly bounded in $y$ along any fixed compact access, and the leading coefficient has uniformly bounded logarithmic variation on a smaller ball. Hence the $\ell_y$ can be chosen uniformly bounded, retaining all initial branch offsets. In odd dimensions the layers have period two in the turns of $\xi$ by the half-integer formulas. In even dimensions
\[
                  W=W_0+P\log\xi,\qquad W^*=W_0^*+Q\log\xi
\]
with single-valued coefficients on the product, and $P,Q$ restrictions of entire functions of $X$. The reflected subscript here labels the second expansion. Indeed, for integer $\nu$ the regular kernel $s^{-\nu}J_\nu(ks)$ is entire in $s^2$, the negative-power principal part of the other kernel is finite, and the remaining regular and logarithmic series have coefficients bounded by $C^{j+1}(1+j)^C/(j!)^2$. The coefficients, or each of the two determinations in odd dimension, have moduli bounded by $\exp(C\sqrt{|\xi|})$. Thus on any fixed finite sector and sheet number $m$ the joint zeros satisfy
\[
                  k|\Im\xi|\le C\sqrt{|\xi|}+\log(1+|m|)+C.          \tag{4}
\]
Use the larger reciprocal incident modulus. In odd dimension take only the two determinations.

## 3. Volume control and the logarithmic sheets

We record the higher-dimensional divisor estimate. Write $\omega_s=(i/2)ds\wedge d\bar s$ and use $\omega_b$ for the sum over the $n-1$ companion coordinates. Let $A(s,b)$ be nonzero as a holomorphic function on the exterior log cover times $B$, polynomial in $\log s$ with single-valued coefficients, and $\log^+|A|\le C|s|$ on each bounded range of arguments. On compact annular subsectors in $s/R$ times smaller balls, its zero divisor with multiplicity satisfies
\[
                   \int (R^{-2}\omega_s+\omega_b)^{n-1}=O(R).        \tag{5}
\]
Fix an interior companion and a nonzero Laurent coefficient of the top nontrivial log coefficient at that companion. Its maximum modulus on $|s|=R$ is bounded below by a constant times a fixed integer power of $R$. A finite difference through a fixed number of turns extracts this coefficient function up to a nonzero constant. Hence $R^{-1}\log|A(Re^\zeta,b)|$ has a uniform lower bound somewhere on a fixed compact subset of an enlarged connected chart. Subharmonic compactness gives uniform local $L^1$ bounds because the family is locally bounded above and no subsequence tends locally uniformly to minus infinity. Poincaré–Lelong tested against a smooth cutoff times the $(n-1)$st power of the scaled Euclidean form gives (5). See the [planar estimate and references](unrestricted-positivity.md). Only one complex coordinate is scaled, so the corresponding unscaled volume is $O(R^3)$.

If the logarithmic coefficients both vanish, the determination is single valued. Otherwise in even dimension the joint hypersurfaces lie in the same single-valued divisor
\[
                         G=UQ-U^*P=0,\qquad \log^+|G|\le C|\xi|.
\]
It is nontrivial. If only one coefficient is nonzero use nonvanishing of the corresponding total as a germ. If both are nonzero and $G$ were identically zero, the growing incident in $U$ on a fixed sector about the negative imaginary ray would imply $|Q|\le e^{-c_1|\xi|}$ there, $c_1>0$, using the base determination of $U^*$. For a fixed companion with $Q(\cdot,b)$ nontrivial, this contradicts the lower bound on its circular log means as an entire function of $\xi$. The remaining circle contributes at most $O(\sqrt{|\xi|})$.

An unbounded lifted argument would supply, for arbitrarily large $M$, at least $M$ crossings of the negative imaginary ray on distinct sheets with $M\le|m|\le 2M$, using either sign. The minimum radius of the crossings tends to infinity and their maximum is $O(\log M)$ by (4). In fixed small balls around them the common hypersurfaces contribute unscaled volume at least a fixed positive constant per crossing by analytic volume monotonicity. Two different sheets cannot share points there, since a shared zero forces $P=Q=0$, hence a base-sheet joint zero, impossible by (4) in those balls. But summing (5) for $G$ over dyadic annuli gives at most $O((\log M)^3)$ volume. This proves the bounded-sheet reduction. In the single-valued or two-sheet cases the narrowing sectors in (4) already give it.

## 4. A strip limit

Choose $\sigma=\pm1$ so that on a tail $\xi=\sigma t^2$ with $\Re t\to+\infty$. On the chosen branch in a fixed sector around the positive real $t$-axis and a smaller $b$-ball, the **whole joint locus** at large radius satisfies $|\Im t|\le B_0$ by (4). There the hypersurface part $Z$ is a closed analytic subset of pure dimension $n-1$ by local irreducible decomposition. It lies in the divisor of
\[
                A(t,b)=W(\sigma t^2,b)W^*(\sigma t^2,b)-1.
\]
This function is nontrivial by continuation back to the real exterior, where both layers decay. It is single valued in $t$ in odd dimension and polynomial in $\log t$ with single-valued coefficients in even dimension. Its log growth is $O(|t|)$ on bounded angular intervals. From (5) on annular subsectors,
\[
                \int_Z(\omega_b^{n-1}+R^{-2}\omega_t\wedge\omega_b^{n-2})
                    =O(R).
\]
To remove the scaling loss, let $u=\Im t$ and use a nonnegative smooth cutoff $\chi(t/R,b)$ equal to one on a smaller product. Integration by parts with the closed integration current of $Z$ gives
\[
 \int_Z\chi\,\omega_t\wedge\omega_b^{n-2}
       =\int_Z u^2 i\partial\bar\partial\chi\wedge\omega_b^{n-2}=O(R).
\]
Indeed $i\partial\bar\partial u^2=\omega_t$, $|u|\le B_0$ on $Z$, and the Hessian form of the cutoff is bounded above and below by constant multiples of $\pm(R^{-2}\omega_t+\omega_b)$. This controls the unscaled volume, including at singular points.

Use order $R$ disjoint boxes centered at real $T\in[R,2R]$, with $|\Re(t-T)|<2$, $|\Im t|<B_0+2$, and $b$ in a fixed smaller ball about $b_*$. One box has uniformly bounded unscaled volume for each large dyadic $R$. Translate by $-T$ and take a locally Hausdorff convergent subsequence. By [Bishop analytic compactness](https://link.springer.com/content/pdf/10.1007/s40590-026-00856-7.pdf) the limit is analytic. For each real $s\in[-1,1]$ the path crosses $\Re(t-T)=s$ with $|\Im t|\le B_0$ and $b$ tending to $b_*$. Thus the limit meets the complex line $b=b_*$ with an interior accumulation point. Restriction of its local defining equations to that line forces the entire line in the box into the limit. This contradicts $|\Im t|\le B_0$, proving the required contact with the wall.

## 5. The contact must be tangential

Every $X=x+it$ on the physical continuation component satisfies $S_y(X)\ne0$ for **every** $y\in K$. Indeed the real set of source zeros is the sphere
\[
              \{x+v: v\cdot t=0,\ |v|=|t|\}.
\]
It depends continuously in Hausdorff distance on $(x,t)$, shrinking to a point when $t=0$. Along a compact access it stays a positive distance from $\Sigma$ and starts outside the solid. Even if it is disconnected, its minimum signed distance to the solid cannot become negative without passing through zero.

If $c=2h\cdot y$ for an interior point, the functions $S_Y(X)/\lambda$ of the real variable $Y$ converge in $C^1$ on compact sets to $c-2h\cdot Y$. The real and imaginary parts of $h$ are independent, so a zero persists on an interior two-disk through $y$ by the inverse function theorem or local degree. This is impossible. At any contact on $\Sigma$ the outward normal must belong to the real span of $\Re h,\Im h$, since otherwise the affine fiber through that point enters the interior. This proves assertion 2.

**Corollary.** For $n\ge3$ there is no holomorphic family of offsets $c(h)$ on a nonempty open patch of projective null directions for which all the indicated ends are accessible. Take local holomorphic representatives with $d\cdot h\ne0$. Fix a contact $y_0$ at $h_0$ and approximate it by interior points $y_j$. The nowhere-zero holomorphic functions $c(h)-2h\cdot y_j$ converge to a function vanishing at $h_0$. Hurwitz on complex lines gives $c(h)=2h\cdot y_0$ throughout a smaller patch. Then every real plane spanned by $\Re h,\Im h$ in this patch contains the fixed normal at $y_0$. This is impossible since the projective null directions parametrize the oriented real two-planes, and an arbitrarily small rotation can move a two-plane off a fixed nonzero vector. This argument only needs the family of limiting data to be holomorphic. The paths can be chosen separately.

The theorem gives no general continuation past a source quadric. It also leaves open null ends with divergent second-order ratio or incidence orthogonal to the limiting direction, and common germs without any such escaping end.
