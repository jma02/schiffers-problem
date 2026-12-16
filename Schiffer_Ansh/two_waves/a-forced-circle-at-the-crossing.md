# A whole circle is forced in the limit of the surrounding obstacles

Take the planar sound-soft problem, scaled to $k=1$, and the radii $a<b$ of the [crossing of orders 1 and 20](two-prescribed-annulus.md). Take two **fixed nonparallel** incident directions. Compare
$$
                       K_n\cup C_n,\qquad W_n\cup C_n              \tag{1}
$$
in a fixed ball. The central walls are $C^2$ radial graphs tending in $C^2$ to the circles of radii $a,b$ respectively. Use closed solids, $C^2$ boundaries and connected exteriors. The common material $C_n$ lies in $|x|\ge b+\delta$ for a fixed $\delta>0$. No assumption on capacity, spacing, shape, number or relative sizes of the common components is made.

**Theorem.** If both full complex far-field patterns agree for all $n$, then
$$
                 \sup_{|x|=b^2/a}\operatorname{dist}(x,C_n)
                                   \longrightarrow0 .             \tag{2}
$$
More precisely let $C$ be any Hausdorff limit of the common material. Every ray from the origin hits $C$. Write $r(\theta)$ for its first hit radius. For every $\epsilon>0$ the set
$$
             \{\theta:\ |r(\theta)-b^2/a|\ge\epsilon\}              \tag{3}
$$
is finite. In particular every first hit radius is at most $b^2/a$. Thus if the common material stays beyond $b^2/a+\epsilon$, or stays out of one fixed open disk meeting that circle, the **two prescribed waves distinguish the obstacles eventually**.

For opposite directions the theorem also holds provided no nonzero fixed real standing wave $A\cos(d\cdot x)+B\sin(d\cdot x)$ has its scattered field for the smaller obstacle tending to zero on a subsequence in the far exterior. The two directions here are $d,-d$.

The location in (2) comes from the two circle equations in independent coordinates $z,v$. At $z=b^2/a$ the second coordinate $b^2/z$ of the outer zero is exactly on the inner circle. Away from this radius we obtain a restriction on *all sufficiently short fluid paths*. A long detour around a group of obstacles is not required.

## 1. Normalization, growth and the planar order of paths

Assume matching throughout. The [local growth proof](local-field-growth-at-the-nearest-component.md), Section 1, gives four real fields $U_n$ of the smaller obstacle, obtained by taking a basis orthonormal in the gap followed by a fixed real basis change. Pass to subsequences throughout. In the limiting gap they converge to the real and imaginary parts of
$$
              Z_j(s)e^{ij\theta},\quad
              Z_j=c_j J_j+s_j Y_j,\qquad j=1,20,                 \tag{4}
$$
in polar coordinates $(s,\theta)$, where the real radial functions vanish simply at $a,b$. Write $U^*$ for this four-entry real column.

We recall two uniform bounds from the [fluid disk proof](planar-doubling-along-fluid-paths.md), Sections 1–4.

* For any fixed nonzero real row $\ell$ on these four entries, and for every $h>0$, each of $\{\pm\ell U_n>2h\}$ has at most a fixed number of components reaching values $\pm\ell U_n>10h$ in the enclosing ball. The bound is independent of $n$ and $h$.
* On every compact subset of the connected limiting fluid reached from the gap we have smooth convergence to $U^*$, and $C^1$ convergence up to the moving inner wall in a fixed collar as in the local growth proof.

For the first bound write the row in the original plane-wave basis and divide its coefficients by their Euclidean length. Along any subsequence we can obtain subsequential convergence of the coefficients and smooth convergence in the far exterior by [the uniform exterior estimate](unrestricted-planar-enclosure.md). The limiting real field there is nonzero by the distinct incident frequencies. In the opposite case a zero real limit would imply a silent standing wave on that subsequence, exactly as in [the local capacity proof](vanishing-local-capacity-near-the-crossing.md), Section 3. This verifies the hypothesis of the fluid disk proof even if the basis change in the gap was unbounded. Its count applies to all levels and is invariant under the rescaling. Its doubling estimate gives the second bound by chains of disks from the gap and interior estimates. Use coordinate rows for the latter assertion.

There cannot be a connection to infinity in the limiting fluid. Indeed for a single original complex plane wave use the complex version of the same doubling estimate from outside inwards. Its fields are bounded on compact subsets of that connection. Their gap norms are bounded too, since otherwise division by them gives a unit gap limit vanishing on an open disk, impossible by the normalized gap compactness in Section 1 of the local growth proof. Thus the limiting plane wave with its outgoing correction must coincide in the far exterior with a linear combination of (4), which decays at infinity. This is impossible. The argument also excludes infinitely many empty $C_n$. We may therefore take a Hausdorff limit $C$ and every ray has a first hit as asserted.

Here is the planar observation we will use. Take finitely many distinct rays with first hits close to the same point $p$ and radii close to $|p|$. Let $\ell$ be a fixed nonzero row with $\ell U^*(p)=0$, and $h>0$ fixed. Suppose from late points of each ray one can reach **both** signs along paths in disjoint small disks about the respective hits, with
$$
           \pm\ell U_n>10h\ \text{at the tip},\qquad
             \pm\ell U_n>-h\ \text{along the path}.               \tag{5}
$$
For sufficiently close rays and a simultaneous large $n$, their number is bounded by a constant depending on the component count above.

To justify the starting arrangement, one may take a sequence of rays converging in angle and first radius to a limit, and take any finite set sufficiently far in that sequence. Use one small closed topological disk slightly **before** the limiting radius, cutting these rays. Such a disk need not be free of material just because the rays are free. The following choice ensures the needed property. Select an open interval of angles on which the compact initial segments to a common radius $s_0<|p|$ miss $C$ after leaving the gap, with $s_0$ close enough to $|p|$ for $|\ell U^*|<h/4$ on the final short pieces. Take a thin closed annular sector across the finitely many chosen rays in that interval near this radius, with their initial points inside, free of material and with $|\ell U_n|<h/2$. Equivalently, if the limiting ray is blocked earlier, one must make the selection inside such an interval. We address this selection in Section 5. The part from the disk to any fixed preterminal starting point is compact in the limiting fluid, so has $|\ell U_n|<h/2$ eventually by convergence on the selected rays.

Truncate these radial tracks at the last exit from the disk. Their endpoints on its boundary have a cyclic order. Take alternate signs in this order, appending the paths of (5). We can require the end disks to be disjoint from the starting disk and the other tracks. Truncate to an even number of tracks. Their high components at level $2h$ avoid the starting disk. Two of the consecutive positive-negative pairs must have the same ordered component labels if their number exceeds the product of the two bounds. Join the two positive tips in their component and likewise the negative tips. Opposite signs cannot intersect the wrong tracks by the strict margins. This connects alternating boundary points by disjoint paths outside the starting disk on the sphere, contradicting planar separation. The argument works for any fixed finite list of rows and levels by pigeonhole selection.

## 2. The derivatives of the fields at a first hit

We give the local continuation calculation. Rotate so that a candidate limiting point $p$ is the positive real point $r=|p|$, with $r>b$ and
$$
                          r\ne z_*=b^2/a .
$$
A fixed real change of basis removes the phases of (4) caused by the rotation. Use real rows throughout, writing the formulas in signed complex rows $m=1,-1,20,-20$ only for evaluating the reference vectors. Put $V=U^*(p)\ne0$, $q=1/4$, $\lambda=a/b$. We will use small neighborhoods fixed by $p$, along rays sufficiently close in angle and first hit radius. Only **individual** compact initial pieces of these rays need to stay in the limiting fluid. There is no assertion that $p$ itself is the first hit on its ray.

For a fixed late preterminal mark on such a ray and all large $n$, there are auxiliary holomorphic variables $X$ at the mark, continued along fluid paths near $p$ as long as they stay in a fixed chart. They can be taken in a complex Hilbert space, with center $X_*$ from the reference at $p$. On this lift,
$$
   \partial_z U_n=A+B\tau',\qquad
   |X'|\le C(1+|\partial_z U_n|),\qquad
        |\tau'|\le C(1+|\partial_z U_n|).                         \tag{6}
$$
The column $A$ is bounded, $B$ has one or two complex columns according to $r<z_*$ or $r>z_*$, and $\tau$ consists of the corresponding scalar coordinates of $X$. The matrix $B$ stays as close as desired to a fixed $B_*$ by taking the chart small. In this assertion auxiliary functions vary with the configuration but the constants and chart size are uniform for the chosen finite set of rays for all large $n$. The starting state is arbitrarily close to $X_*$ by taking the rays close, the marks late, and then $n$ large.

We require two algebraic properties, in the **real row basis**:
$$
 \begin{aligned}
        &V\notin\operatorname{ran}_{\mathbb C} B_*,\\
        &\Re(B_* t)=0\quad\Longrightarrow\quad t=0
                       \qquad (t\in\mathbb C^{\dim\tau}).          \tag{7}
 \end{aligned}
$$
Here $V$ is viewed as a complex column when taking the range. We prove these facts and the continuation statements explicitly.

### Characteristic histories

Let $\Phi$ denote the complexification of the real fields to the coordinates $z=x_1+ix_2,v=x_1-ix_2$, satisfying $\Phi_{zv}=-q\Phi$. Use an anchor $(c,\bar c)$ in the gap on the selected ray. For trial variables $x,y$ put
$$
       J_{z,v}(x,y)=\sum_{j\ge0}
                        \frac{(-q(x-z)(y-v))^j}{(j!)^2}.
$$
For a moving $z$ define $P$ starting at $\Phi(c,\bar c)J_{c,\bar c}/2$ by
$$
                     dP=J_{z,\bar c}\,\alpha,\qquad
                     \alpha=\Phi_z(z,\bar c)\,dz .
$$
Write $P^z$ for the resulting history. The analogous vertical history $Q^v$ has the same starting data and $dQ=J_{c,v}\,\beta$ with $\beta=\Phi_v(c,v)\,dv$. Then
$$
                  \Phi(z,v)=P^z(z,v)+Q^v(z,v).                   \tag{8}
$$
Indeed the two terms solve the mixed equation, using that $J_{z,\bar c}(z,y)=J_{c,v}(x,v)=1$, and their sum agrees on the two anchored edges. Integration on rectangles gives uniqueness. The trials can be taken on a fixed bidisk with room about every argument here, with the Hilbert norm of square summable Taylor coefficients weighted by its two radii to the corresponding powers. The kernels are entire, bounded in this norm on compact center sets and analytic in both centers. All evaluations and any fixed number of derivatives on smaller bidisks are bounded linear functionals.

At the physical point the vertical history along the reflected access is the conjugate of $P$ with interchanged variables. Thus
$$
         \partial_z U_n=C+\alpha/dz,\qquad
               C=P_x(z,\bar z)+\overline{P_y(z,\bar z)}.                 \tag{9}
$$
The horizontal history can continue along every compact fluid path with its anchor fixed. For example the ordinary boundary single layer and plane wave continue in the product of the physical fluid and its conjugate with the logarithms followed on the paths. This also follows by successive characteristic rectangles. In (9) we use the determination from the access and its conjugate, so the physical rows are always the actual single-valued ones. The independent moving $v$ in the zero equations below need not equal $\bar z$.

**Before the transition.** For $r<z_*$ continue the outer wall as a zero $v=v(z)$ near $b^2/z$. This starts on the wall by a simple scalar row and continues jointly by the identity theorem. All the needed vertical arguments are in a compact part of the conjugated fluid, since at $p$ the second coordinate has radius strictly between $a$ and $b$. Use $X=(P,v)$ and the known $Q^v$. Differentiating the zero in (8) gives
$$
    \alpha=-(P_x+Q_x)(z,v)\,dz
       -\left((P_y+Q_y)(z,v)+\Phi_v(c,v)\right)\,dv .             \tag{10}
$$
This gives (6) with $\tau=v$. The coefficient of $dv$ stays nonzero in at least one fixed row near the reference. Solve that row for $v'$ using the known horizontal germ. This is a holomorphic ordinary differential equation, so the other zero identities persist by continuation.

**After the transition.** For $r>z_*$ let $I$ be the inner coordinate of a second zero with the same $v$. The references are
$$
                       I=\lambda^2 z,\qquad v=b^2/z .
$$
Near the first hit, $I$ lies strictly inside the physical fluid along the earlier part of the ray. Thus at $I$ we have the known horizontal history $P^I$ and anchored derivative $\Phi_z(I,\bar c)$. The vertical history is now an unknown trial function, with $X=(P,Q,I,v)$ and $\tau=(I,v)$. Define
$$
 \begin{aligned}
   A_o&=(P_x+Q_x)(z,v),& D_o&=(P_y+Q_y)(z,v),\\
   A_i&=(P^I_x+Q_x)(I,v)+\Phi_z(I,\bar c),&
   D_i&=(P^I_y+Q_y)(I,v).
 \end{aligned}
$$
The subscript on $P^I_x$ differentiates only the trial. Differentiating the two zeros and eliminating the unknown vertical increment gives
$$
 \begin{aligned}
        \alpha&=-A_o\,dz + A_i\,dI + (D_i-D_o)\,dv,\\
        \beta&=-A_i\,dI-D_i\,dv,\qquad dQ=J_{c,v}\,\beta .         \tag{11}
 \end{aligned}
$$
This is (6) with $B=(A_i,D_i-D_o)$. Solve a nonsingular two-row minor for $I',v'$ using the known $\alpha$. Even if the moving vertical coordinate ceases to be regular these equations continue holomorphically in $z$, with no division by $v'$. The unused identities persist by holomorphic uniqueness.

Here is a justification of the starting germs and uniform chart sizes. On any chosen compact initial segment up to a preterminal mark, convergence of the physical fields and first derivatives gives convergence on the characteristic product of the segment and its conjugate, by the triangle integration in [Section 1 of the inner-wall proof](continuation-through-the-inner-wall.md). One may use a narrow sector and include the inner boundary. In the second case the compact initial path continues strictly beyond $z_*$. Thus on this sector the proof of Sections 1–2 there applies: the common outer zero can be followed to the inner edge, and the two order-one rows give uniform continuation into a collar of the inner edge. That proof is local on the sector. It uses $C^1$ convergence on its product and zero on the two arcs, not any representation of the incident field in the rest of the disk. More explicitly the two zero derivatives there at $z$ near the inner edge are nonzero multiples of the pairs $(z/a,a/z)$ and $(z/b,b/z)$ in signed rows, with nonzero determinant. The displayed system (3) there first extends the horizontal edge for these two rows. The remaining rows follow by the second equation of that system with the recovered coordinates, with the same bounded linear evolution for their histories. Reflection and characteristic integration then give a collar for all four, with convergence. A rotation along the ray merely changes the phases of the signed rows.

Consequently at $z$ near $z_*$ on this radial path we have (11) with both zeros given by actual germs, by the simple roots and the identity theorem from both arcs. Continue along the compact initial segment beyond $z_*$ to the chosen mark. The reference minor is nonsingular throughout by the computation below. The required $P^I$ is known on a fixed narrow region of that segment, including the initial small collar. Equation (11) is an ordinary differential equation in the trial norm with coefficients converging there, so continuation and convergence on the compact segment follow by the usual finite subdivision and continuous dependence. To initialize $Q$ use its integral from the anchor to the short vertical collar. At the reference all continuations are the elementary ones from (4). These arguments are for a fixed preterminal mark. They require no estimates uniform to the material itself.

The neighborhoods for evaluating $Q^v$ in (10) and $P^I$ in (11) need only surround the indicated earlier point of the ray. They may shrink for rays approaching a limit blocked earlier by material. We specify in Section 5 how to keep a **common positive size** at these points. Once chosen, uniform boundedness and convergence of the known coefficients near these points follow from compact access and the triangle formula. In continuing the horizontal germ near the hit, there is no prescribed bound on $\alpha$. From (9) and (10) or (11), the bounded inverse minor gives (6). In particular on any fixed configuration the lift continues locally along all paths staying in the chart and in the fluid, and a path with finite integral of $1+|\nabla U_n|$ has a limiting state if it stays with margin in the chart. This follows also by integration of (6) and ordinary local continuation.

### The two ranks

For signed rows the reference is
$$
       \Phi_m^0(z,v)=(z/\sqrt{zv})^m Z_{|m|}(\sqrt{zv}).
$$
At $p=r$ put
$$
     (Q_b)_m=Z'_{|m|}(b)(r/b)^m,\qquad
     (Q_a)_m=Z'_{|m|}(a)(\lambda r/b)^m .
$$
In (10) the coefficient of $dv$ is a nonzero multiple of $Q_b$. In (11) the two columns at the reference are $\Phi_z^0(I,v)$ and $\Phi_v^0(I,v)-\Phi_v^0(z,v)$, spanning $Q_a,Q_b$ with the first a nonzero multiple of $Q_a$. This gives the minor using signed rows $1,-1$ throughout the continuation, since the two ratios of the signed order-one entries differ by the factor $\lambda^2$. To solve these complex equations one may use constant complex combinations of the real row equations.

The first assertion in (7) follows from [the radial calculation, Section 2](weak-obstacles-at-every-exterior-radius.md), including the nonvanishing of $V$. For the second, return to the real basis. A column with signed pair $c_j e^{\pm jx}$, $c_j$ real, becomes $(c_j\cosh(jx),-i c_j\sinh(jx))$ in each cosine and sine pair. The outer column has $x=\log(r/b)>0$, giving injectivity by itself. When the inner column is present, it has $x=\log(\lambda r/b)>0$ as well. Both two-by-two coefficient matrices for the coshes and for the sinhes are invertible: the radial derivative ratios at $a,b$ are positive for order 1 and negative for order 20, by their different interior zero counts. This proves (7). The sine calculation for the inner column is exactly the one that degenerates at $r=z_*$.

## 3. Several levels of a real field

Fix the reference at $p$ and choose three orthonormal real rows $\ell_1,\ell_2,\ell_3$ perpendicular to $V$ in $\mathbb R^4$. Write $\Pi$ for projection onto their span, and $\Pi_0=1-\Pi$ for the complementary projection. By the first part of (7) we can choose $\kappa>0$ sufficiently small that
$$
       Q(Y)=|\Pi Y|^2-\kappa|\Pi_0Y|^2
$$
has strictly positive Hermitian extension on $\operatorname{ran}_{\mathbb C} B_*$. Indeed $\Pi$ is injective there. In a small chart about $X_*$ the same strict estimate holds uniformly for $B$ in (6). Put $Y=U_n-V$. By (6), $\Delta U_n=-U_n$ and holomorphy of $X$, in the chart with $|Y|$ small there are fixed $\epsilon_0,c_0>0$ such that
$$
       \Delta\left(Q(Y)-\epsilon_0\|X-X_*\|^2\right)
                                 \ge c_0|\nabla U_n|^2-C .         \tag{12}
$$
In fact the quadratic gradient term from $Q$ is eight times its Hermitian form on $\partial_z U_n$. The bounded $A$ costs a constant and at most half the positive bound by Young's inequality. The Laplacian of the squared holomorphic norm is $4\|X'\|^2$, absorbed using (6). This argument uses the real row basis.

Choose a state radius $\rho$ within that chart and then a field radius $D>0$ very small compared with $\sqrt{\epsilon_0}\rho$, with $D<|V|/4$. Take $a_0>0$ much smaller than $\kappa D^2$, and choose $h_{\max}>0$ small enough that
$$
         3(10h_{\max})^2(1+\kappa)<\kappa D^2/16 .
$$
Reduce $D$ first if necessary so $D^2<1/8$ and $\epsilon_0\rho^2/4>4D^2$. Take a fixed large integer $M$ with $60/M<a_0/4$, and the $M$ levels $h_j=2^{j-M}h_{\max}$, $1\le j\le M$. All choices are independent of $n$.

Consider a small fixed physical disk about a selected ray's first hit, lying in the neighborhood of $p$ where (6) holds. Take a preterminal seed on this ray sufficiently close to the hit. Suppose **none** of the $3M$ choices of $(\ell_i,h_j)$ admits (5) for both signs from the seed within this disk. For each choice pick a missing sign $\sigma_{ij}$. In the open fluid part of the disk let
$$
       f_{ij}=1+\sigma_{ij}\ell_i U_n/h_j
$$
on the component of $\{\sigma_{ij}\ell_i U_n>-h_j\}$ containing the seed, and set it to zero everywhere else in the fluid disk. We take the seed values with $|\ell_i U_n|$ much smaller than the least level, possible by convergence before the hit and proximity to $p$. Every $f_{ij}$ lies between zero and 11 by the missing sign. In the fluid it is locally Lipschitz and
$$
                      \Delta f_{ij}\ge-C
$$
in distributions where $|Y|<D$. To see this, on its chosen component take the positive part after subtracting a small positive constant, and zero elsewhere. This vanishes near the relative boundary of the component on compact fluid subsets. Use convex approximation and the equation there and decrease the constant to zero. Constants may depend on the chosen finite list of levels.

Set $f_i=M^{-1}\sum_j f_{ij}$. The point in using many levels is that
$$
          f_i\le 1+20/M,\qquad
          f_i=0\quad\text{if }|\ell_i U_n|>10h_{\max}.           \tag{13}
$$
Indeed only terms with $h_j\ge|\ell_i U_n|/10$ can be active. Their possible excesses over one sum to at most 20 by the geometric series, irrespective of the signs. Near the seed we can make each average arbitrarily close to one.

Continue the state from the seed along arbitrary fluid paths in the disk staying in $|Y|<D$, $\|X-X_*\|<\rho$. On each such lift use the function
$$
        g=a_0+\sum_{i=1}^3(f_i-1)+Q(Y)-\epsilon_0\|X-X_*\|^2 .
                                                                    \tag{14}
$$
Take $a_0<\min(\kappa D^2/32,1/16)$ and $\kappa<1$. This function is negative near either stopping boundary, uniformly. In fact if $|Y|\ge D/2$ and one projection exceeds $10h_{\max}$ in absolute value, (13) loses a full unit in that entry. Otherwise
$$
                  Q(Y)\le 3(10h_{\max})^2(1+\kappa)-\kappa D^2/4 .
$$
For $\|X-X_*\|\ge\rho/2$ use $Q(Y)\le D^2$. At the seed (14) is at least $a_0/2$ by taking the fixed data close enough to the reference. On its positive set (12) gives
$$
                          \Delta g\ge c_0|\nabla U_n|^2-C .        \tag{15}
$$

We use the nonnegative supremum $H$ of (14) and zero over lifts reaching each physical point. It is zero if no lift is present. It vanishes near material points inside the disk, since there $|U_n-V|>D$ by the actual trace, for each fixed configuration. The following properties hold in the disk:
$$
       0\le H\le C,\qquad
       |\nabla H|\le C(1+|\nabla U_n|),\qquad
       \Delta H\ge c_0|\nabla U_n|^2-C \quad\text{on }\{H>0\}.
                                                                    \tag{16}
$$
Here is justification for taking the supremum, including possible monodromy. Every lift with nonnegative value has the fixed margins just proved. On a small ball about an interior fluid point the field and its derivatives are bounded for that configuration. Short straight additions therefore continue any positive lift with room in the chart by (6). More explicitly the horizontal increment in (9) stays bounded there along such additions, and the holomorphic ordinary differential equations continue along the short radii. The resulting branches are holomorphic on a small disk: radial solutions depend continuously on the endpoint and agree with ordinary local continuations by uniqueness along each compact radius and nearby paths. The radius can be chosen uniformly over positive lifts for a fixed configuration and a compact fluid patch, using the margins and (6). If needed the state norm and field on the additions can be kept below $3\rho/4$ and $3D/4$. The horizontal edge has no singularities on such a fluid disk. Thus all positive values in a still smaller ball are supplied by functions defined on a common neighborhood there. The derivative bound follows by appending segments in both directions and (6), giving local Lipschitz continuity, also at a zero of $H$. For the distributional inequality locally subtract a smooth function with Laplacian $c_0|\nabla U_n|^2-C$. The mean value inequality for the supremum follows by taking near maximizers at the center. This proves (16) since the supremum is continuous. This construction counts each physical point just once.

## 4. Energy needed to go from the seed to the material

For each fixed selected ray, let the seed tend to its first hit sufficiently slowly with $n$. This means choosing a sequence of fixed marks tending to that hit, and proceeding to each next mark only when the compact access, field convergence, state estimates and smallness on the final approach from Section 1 hold there and along the preceding segment. The required closeness at the seed in (14) is secured by first choosing the rays close enough to $p$. The initial segment from the starting disk through the seed then stays within $|\ell_i U_n|<h_1/2$. The distance of the seed to actual material tends to zero by Hausdorff convergence. Join to a nearest point by a segment of length $s\to0$. Its open part is in the fluid. The selected physical disk about the hit is fixed before letting $n$ tend to infinity.

Suppose the construction of $H$ is possible on a subsequence. Along this segment $H$ goes from at least $a_0/2$ to zero. A cutoff $\chi$ about the seed, one up to distance $\sqrt s$ and zero from $s^{1/4}$ onwards, linear in log radius between, has Dirichlet integral $O(1/|\log s|)$. Test the last inequality of (16) by $\chi^2(H-a_0/16)_+$. This has compact support in the positive region and is admissible by approximation. Integrating by parts and absorbing the gradient cross term in half the integral of $\chi^2|\nabla H|^2$ on $H>a_0/16$ gives
$$
          \int_{\{|z-\mathrm{seed}|<\sqrt s,\ H>a_0/8\}}
                                    |\nabla U_n|^2=o(1).           \tag{17}
$$
The other errors are bounded by the cutoff energy and a constant times the area of the support.

To see why (17) contradicts the transition we give the area argument. By the second property of (7), there is a fixed real linear map $L:\mathbb R^4\to\mathbb C^{\dim\tau}$ satisfying
$$
                            L(2\Re(B_*t))=t .
$$
It is defined first on the range of the injection and extended linearly. On $H>0$ write $LU_n$ in real pairs $(X_j,Y_j)$. There is an estimate
$$
             |\nabla U_n|^2\le C\sum_j\det D(X_j,Y_j)+C .          \tag{18}
$$
Indeed (6) gives the physical differential $dU_n=2\Re(B_*\tau'\,dz)$ up to an error of norm at most $O(1)+\varepsilon|\tau'|$ with $\varepsilon$ arbitrarily small by chart choice. After applying $L$ the leading differential is complex linear. The sum of its real pair determinants is $|\tau'|^2$. Expanding the determinants and absorbing the errors proves (18). Only one lift with positive value is needed at each point, since the functions in (18) are single valued.

Use the smooth length factor
$$
                       \Lambda^2=(10t/s)^2+|\nabla U_n|^2
$$
on the reached positive set, with $t>0$ small and fixed. By (16) the variation of $H$ is bounded by $C_1$ times the length in this metric for $s$ small. This holds along paths by the local segment comparison used for (16). Take centers on the transition where $a_0/4\le H\le 3a_0/8$, their values separated by $3C_1 t$. There are at least $c/t$ such centers for sufficiently small $t$. Their intrinsic radius-$t$ balls are disjoint. The radius-$2t$ balls are contained in the region in (17), inside the ordinary disk of radius $2s$ about the seed. They have compact closure within the positive set for each fixed configuration: their ordinary radii are at most $s/5$, and $H$ stays strictly above $a_0/8$ for small $t$ by the variation bound. In particular they cannot reach material.

Each intrinsic radius-$t$ ball has area in the metric at least $c_2 t^2$ with $c_2>0$ independent of $t,s$. In fact on every smoothly bounded subdomain $B$ compact inside the larger ball,
$$
                     \int_B\Lambda^2\le
                           C\left(\int_{\partial B}\Lambda\,dl\right)^2 .
$$
The ordinary area term uses the planar isoperimetric inequality. For (18) apply Green's formula to the Jacobians, subtracting a constant from $X_j$ on each boundary curve in $\int X_j\,dY_j$. Each contribution is bounded by a constant times the squared metric length of the curve. The ball estimate follows by coarea as in [Section 5 of the area proof](terminal-null-vector.md): approximate distance smoothly with error $\gamma$ and gradient at most $2\Lambda$ on the compact patch. On sublevels between $2\gamma$ and $t-2\gamma$ the area $M$ satisfies $M'\ge c\sqrt M$ almost everywhere. Integrate the inequality for $\sqrt M$ and let $\gamma\to0$. Compactness here allows direct local convolution of the distance in the region of these levels.

Summing now gives $c_3t\le Ct^2+o(1)$ by (17) and the ordinary radius $2s$. Choose $t$ sufficiently small and let $n$ tend to infinity, a contradiction. Thus for each selected ray and every sufficiently large $n$, **some** one of the fixed $3M$ choices admits both signs in (5). The proof was by contradiction on any failing subsequence, so this holds simultaneously on a fixed finite set of rays.

## 5. Selection of the rays and conclusion

The function $r(\theta)$ is lower semicontinuous by compactness. Suppose first that it exceeds $z_*$ somewhere. There is an open interval on which it exceeds $z_*$ by a fixed positive amount. Choose a continuity point inside that interval. For completeness, on any interval where a bounded lower semicontinuous function has supremum $S$, there is a smaller open interval where its values exceed $S-\epsilon$. Take nested closed subintervals with interiors, decreasing lengths and oscillations tending to zero, each inside the preceding interior. Their common point is a continuity point.

Take the first hit on this continuity ray as $p$. Points on arbitrarily many distinct rays can be chosen arbitrarily close to it in angle and first radius. All the compact initial segments needed for $P^I$ in (11) lie a fixed positive distance from $C$ for these rays by the clearance on the continuity ray up to slightly beyond $\lambda^2|p|$. The same applies up to slightly beyond $z_*$ for starting the continuation. Thus (6)–(14) use fixed constants and a fixed finite list of rows and levels. After this list is chosen we can take the common starting sector in Section 1: choose $s_0<|p|$ sufficiently close, use clearance on the continuity ray up to $s_0$, and then take rays sufficiently close. Choose an arbitrarily large finite number of them, with disjoint end disks avoiding the other tracks, and the seeds as in Section 4. The simultaneous conclusion of that section contradicts Section 1 by pigeonhole selection. This proves $r(\theta)\le z_*$ everywhere.

Suppose now that infinitely many distinct rays have $r(\theta)\le z_*-\epsilon$. Among limit radii of sequences of distinct rays with this property take the smallest, $r_0$. It exists since the radii lie in a compact interval and the set of such limit radii is closed by diagonal selection. Choose a sequence attaining this limit and with angles tending to an angle $\theta_0$. Put $p=r_0 e^{i\theta_0}$. This time $p$ need not be the first hit on its ray. All vertical arguments in (10) near the hit have conjugates in a fixed compact part of the open gap because $b<r_0<z_*$. Thus the estimates at the hit again have uniform chart sizes. The starting histories converge on the individual preterminal paths for each fixed ray as used in Section 4. The limit reference histories depend continuously on the angle and the final point along these rays, by their explicit construction from (4), even if the limiting ray is blocked.

Choose the finite list and then $s_0<r_0$ sufficiently close as in Section 1. There are only finitely many angles with first radius $\le s_0$ by minimality of $r_0$. After restricting to a short interval about $\theta_0$ and removing those angles, one remaining interval contains infinitely many of the chosen rays. Any finite selection in it lies in a compact subinterval avoiding all the removed angles, so a thin closed annular sector at $s_0$ is free and has compact access from the gap. Its thickness can depend on the finite selection. Again (5) on too many rays gives the contradiction. This proves (3).

Outside a countable set the first radius is exactly $z_*$. Closedness gives the entire circle in $C$. Finally, a failure of (2) would give a subsequence with a Hausdorff limit missing a point of the circle by compactness of the enclosing ball. This proves the theorem.

**What worked.** Each scalar component perpendicular to the limiting value can be tested at several levels. If for every level and row one of the two sign excursions is inaccessible, averaging the one-sided functions at geometric levels keeps the upper bound close to one. The differential equation of the two complex zeros then gives an energy estimate in the remaining real direction too. Taking a supremum over the lifts avoids assuming that auxiliary analytic continuations return to their initial values on loops.

**What remains.** When $r=b^2/a$, one reference column of the derivative system is real, so the area argument (18) does not apply by this proof. This result excludes all other persistent first radii as stated, but does not exclude a sequence accumulating on the forced circle. It concerns the specified central limit and does not require or prove that a general match has such a limit.

[Checks](check_forced_circle.py) test the signs in the characteristic histories, the two ranks and the geometric average. They concern finite calculations only.
