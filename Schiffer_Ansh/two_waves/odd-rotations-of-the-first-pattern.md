# A finite rotation of the first pattern can force two-wave uniqueness

Let $n\ge3$, fix $k>0$, and prescribe any two **nonparallel** unit directions $d_1,d_2$ in advance. The obstacles are bounded sound-soft solids with $C^2$ boundaries and connected exteriors. Disconnected material and bounded components of the common fluid are allowed.

Choose a center $c$ and a two-plane perpendicular to $d_1$ on which $d_2$ has nonzero projection. Write $Q$ for rotation through $2\pi/N$ in that plane fixing its orthogonal complement, where $N=2m+1\ge3$ is odd. Use centered far fields

$$
      F_D(\hat x,d)=e^{ik(\hat x-d)\cdot c}u_D^\infty(\hat x,d).
$$

These are the fields for the translated obstacle $D-c$. Let $j_{s,1}$ denote the first positive zero of $J_s$. Write $\nu=(n-2)/2$.

**Theorem.** Suppose the first measured pattern has the finite symmetry

$$
                 F_D(Q\hat x,d_1)=F_D(\hat x,d_1)
                              \quad(\hat x\in S^{n-1}).
\tag{1}
$$

Let $R$ be a radius about $c$ containing the obstacles under comparison. If

$$
                            kR\le j_{\nu+N/2,1},
\tag{2}
$$

then every obstacle producing (1) within this radius is itself invariant under that rotation about $c$. Consequently equality of the two measured patterns implies equality of the obstacles. In fact at the second incidence it suffices to compare just the two functions

$$
        \frac1N\sum_{h=0}^{N-1}e^{-2\pi i l h/N} F_D(Q^h\hat x,d_2),
                      \qquad l=m,-m .
\tag{3}
$$

The simpler condition $N\ge 2kR$ suffices. The order need not be prime. The theorem only requires a finite rotation of the first pattern. Its angular Fourier series can have infinitely many nonzero terms.

A radius for **all** competitors can be obtained from the first measurement alone. Continue the outgoing spherical expansion given by the pattern from infinity, taking $R$ large enough that it defines a solution of modulus strictly less than one on and outside that sphere. Such a choice exists by convergence beyond an enclosing ball and decay. Any competitor reaching or exceeding $R$ would have a farthest boundary point where its outgoing field equals that expansion by continuation from infinity, yet has modulus one to cancel the plane wave. Thus whenever such an $R$ passes (2), the conclusion holds against arbitrary admissible rivals without a prior on their size or symmetry. Alternatively one can use a known enclosure.

**Example.** In three dimensions for $kR=5$, invariance of the first pattern under a rotation by $2\pi/7$ around the first direction suffices, since $j_{4,1}>5$. Indeed for $0<x\le5$ put $t=x^2/4$. The alternating series gives $4!(2/x)^4J_4(x)\ge 1-t/5+t^2/60-t^3/1260$, since terms decrease from the linear term on. This polynomial is decreasing and positive at $25/4$. The second prescribed direction can be arbitrarily close to the first, provided it is nonparallel. In the known-enclosure setting one can take seven disjoint equal balls arranged at the vertices of a regular heptagon around the axis. The competing obstacle need not be a union of balls.

The [earlier angular-order result](one-angular-order-of-the-second-wave.md) uses finite Fourier support to deduce continuous rotational symmetry. Here the main issue is inheriting a **finite** symmetry from (1). A rotation of the second incidence alone would rotate an unknown rival as well. Thus one cannot simply apply the [common symmetry argument](../scratchpad2/common-cyclic-character.md) at the outset.

## 1. An energy bound for disjoint rotations

Translate $c$ to zero. Write $x=(\rho\cos\phi,\rho\sin\phi,y)$, $y\in\mathbb R^{n-2}$, and $r=|x|$. Suppose $C$ is an open subset of $B_R$ disjoint from $QC$. For $f\in H^1_0(C)$ extended by zero we have

$$
               \int |\nabla f|^2\ge
                   \frac{j_{\nu+N/2,1}^2}{R^2}\int |f|^2 ,
\tag{4}
$$

Indeed each interval of the angular section of $C$ has length at most $2\pi/N$, since a longer interval contains two angles differing by the rotation step. The one-dimensional Dirichlet inequality gives

$$
                \int |\partial_\phi f|^2\,d\phi\ge
                     (N/2)^2\int |f|^2\,d\phi .
$$

This is valid first for smooth compactly supported tests. Put $s=N/2$, $\lambda=j_{\nu+s,1}^2/R^2$. The positive function

$$
             g=\rho^s r^{-\nu-s}J_{\nu+s}(\sqrt\lambda\,r)
                           \qquad (0<\rho,\ r<R)
$$

satisfies $(-\partial_{\rho\rho}-\rho^{-1}\partial_\rho-\Delta_y+s^2/\rho^2)g=\lambda g$ by the Bessel equation. Integration by parts in $\rho,y$ with weight $\rho$ shows that

$$
  \int\big(|\nabla_{\rho,y}f|^2+(s^2/\rho^2-\lambda)|f|^2\big)
              =\int g^2|\nabla_{\rho,y}(f/g)|^2\ge0.
$$

Here the integrals use full Euclidean volume. Every compact subset of $C$ misses the axis since all points of the axis are fixed by $Q$. Approximation gives (4).

We use (4) for bounded connected components of the nonzero set of a total field at $d_1$. On each such component both real and imaginary parts belong to $H^1_0(C)$ since the field is continuous, has zero boundary values and finite energy there. For example, truncate the positive and negative parts of each real component at a small positive height and pass to the $H^1$ limit. These two functions are independent. A relation would continue throughout the connected physical exterior and would make a nonzero real combination of the cosine and sine of the incident phase tend to zero at infinity. Thus $k^2$ is a Dirichlet eigenvalue of multiplicity at least two on $C$. The first eigenvalue on a connected bounded open set is simple, so $k^2>\lambda_1(C)$. Consequently under (2) no such component inside the ball can be disjoint from its rotation. This also handles equality in (2).

## 2. More than half the rotations contain each exposed wall

Let $D_h=Q^hD$, $E_h=\mathbb R^n\setminus\overline D_h$, with indices modulo $N$, and let $u_h$ be their total fields at $d_1$. Since $Qd_1=d_1$, rotation covariance and (1) give the same first pattern for every $h$ and $u_{h+1}(x)=u_h(Q^{-1}x)$. Let $H$ be the unbounded component of $\bigcap_h E_h$. It is invariant under $Q$.

We recall two facts about equal first patterns.

1. Let $G_{ij}$ be the unbounded component of $E_i\cap E_j$. The two fields agree on $G_{ij}$. Any connected component of $\{x\in E_i:u_i(x)\ne0\}$ meeting $G_{ij}$ stays in it, since $\partial G_{ij}$ within $E_i$ is on $\partial D_j$ and the common value tends to zero there. Hence at any nonzero point of $G_{ij}$ the two nonzero components are exactly the same open set. The analogous containment holds for $H$ and any $u_i$ by the same boundary argument with the finite union of walls.
2. If two candidates share a relatively open boundary patch with the same exterior side adjacent to $G_{ij}$, their entire connected boundary components containing it coincide. We use the [boundary contact proof, Section 2](../scratchpad/finitely-many.md), including for $C^2$ walls. Its input is [boundary doubling for harmonic functions in $C^1$-Dini domains](https://ems.press/content/serial-article-files/39111#page=6), applied to $e^{ks}\Re u_i(x)$ with an extra real variable $s$. The proof rescales a putative positive separation near same-side contact by the graph gap. The resulting nonzero harmonic polynomial would vanish on two parallel planes, which is impossible by successive odd reflections and polynomial growth in the normal variable. Propagation along the common component then gives the stated fact.

Select a minimal subcover of $\partial H$ by whole connected boundary components of the $D_h$. There are finitely many by compactness and the boundary charts. Each selected surface $\Gamma$ has a relatively open patch $S\subset\partial H$ where $H$ occupies its exterior side locally. Indeed choose a point not in the other selected surfaces. In a small chart the only possible boundary of $H$ is on $\Gamma$. The exterior side is connected and meets $H$, and its interior side belongs to a solid with that boundary.

Call an index an owner of $\Gamma$ if $\Gamma$ is a whole boundary component of $D_h$. **Two consecutive indices cannot both fail to own $\Gamma$.** Suppose $i,i+1$ do. The closed subsets of $S$ on their respective walls have empty relative interior by fact 2, since $H\subset G_{ij}$ for every pair. Neither solid contains an interior point on $S$, which is approached from $H$. Hence there is a point of $S$ with a whole small ball in $E_i\cap E_{i+1}$. The ball meets $H$ so lies in $G_{i,i+1}$. On its side inside a solid owning $\Gamma$, choose a point with nonzero common field, possible by unique continuation.

Let $C$ be the nonzero component through that point, common to $u_i,u_{i+1}$ by fact 1. It does not meet $H$ and lies in $B_R$ since the exterior of the ball is in $H$. Both $C$ and $QC$ are nonzero components for $u_{i+1}$. If they intersect, they are equal. In that event $C$ is invariant under $Q$ and, being in $E_i$, must be in **every** $E_h$. This contradicts the choice of a point inside an owning solid. Thus $C$ and $QC$ are disjoint, contrary to Section 1. This proves the assertion without any connectedness requirement on the pairwise intersections of the exteriors.

The missing indices consequently form a subset of a cycle of odd length $2m+1$ with no neighbors. There are at most $m$ of them, so each surface is owned by at least $m+1$ indices. **Any two selected surfaces have a common owner** and hence are disjoint if distinct.

## 3. The visible surfaces exhaust each obstacle

Since the selected surfaces are pairwise disjoint, their respective intersections with $\partial H$ are both relatively closed and relatively open by the same exterior-side chart argument. Thus every selected surface is entirely in $\partial H$. Each bounds a solid on its bounded side by separation of space by a compact embedded hypersurface. The connected unbounded $H$ is outside each, and no surface can lie inside another because $H$ approaches every point of each. The closed solids are therefore disjoint. Their complement is connected by detouring paths along disjoint outer collars. As the boundary of $H$ consists exactly of the selected surfaces, this complement is $H$. In particular rotation permutes the selected surfaces and their bounded insides.

Suppose some $\Gamma$ is missing from $D_i$. A point of its exposed patch is then in $E_i$. Immediately inside the corresponding bounded solid there is a nonzero component $C$ of $u_i$, by the same choice of a nonzero point as in Section 2. This component cannot meet $H$ by fact 1, and hence stays inside that bounded solid. Indeed $C$ is open and no boundary point of $H$ has a neighborhood disjoint from $H$.

If $Q\Gamma=\Gamma$, all rotations of an owner would own it, contrary to the missing index. Therefore the bounded solid and its rotation are disjoint. This gives $C\cap QC=\varnothing$, again contradicting Section 1. All selected surfaces thus belong to every candidate. Now $H$ is both open and relatively closed in every connected $E_i$, so $E_i=H$ for all $i$. Equality of exteriors gives equality of the regular solids. This proves the symmetry assertion.

## 4. Two angular projections of the second measurement

Let the two candidates now have the symmetry just proved and agree in (3). For each, with total field $U$ at $d_2$, set

$$
 V_l(x)=\frac1N\sum_{h=0}^{N-1} e^{-2\pi i l h/N} U(Q^h x),
                         \qquad l=\pm m .
$$

The fields have zero boundary values and satisfy $V_l(Qx)=e^{2\pi i l/N}V_l(x)$. Their incident terms are the same for both candidates, and (3) is their scattered far field. Thus for each $l$ the two candidates' $V_l$ agree in the unbounded common exterior $G$.

Suppose the obstacles differ. Choose a candidate whose exterior $E$ has a nonempty open subset in the other solid. Then $C=E\setminus\overline G$ is nonempty, bounded by $B_R$ and invariant under $Q$. It need not be connected. The fields $V_m$ and $\overline{V_{-m}}$ of this candidate have zero boundary values on $C$. At the candidate's own boundary this is the Dirichlet condition, and on $\partial G$ in $E$ it follows by equality from $G$ and the other candidate's boundary condition. As before they belong to $H^1_0(C)$.

These two functions are complex linearly independent on $C$. Indeed a dependence continues to the connected exterior $E$. At infinity the sum of the incident terms would tend to zero since both scattered terms decay. The $N$ distinct directions $Q^{-h}d_2$ and the $N$ negatives of those directions are disjoint sets. The projection onto the rotating two-plane is nonzero and an odd-order rotation never sends it to its negative. A finite sum of distinct plane waves tending to zero has all coefficients zero, by averaging the squared modulus over expanding balls. All the weights in both sums are nonzero, proving independence. The argument only uses decay of the conjugate scattered field.

Both functions have the **same** transformation law of index $m$. Their span, extended by zero, is a complex two-dimensional Dirichlet trial space in $B_R$ with Rayleigh quotient $k^2$ throughout, since both solve the eigenvalue equation on $C$.

In this transformation class there is at most one complex ball eigenfunction dimension below $j_{\nu+m+1,1}^2/R^2$. Here is the count. The azimuthal orders are congruent to $m$ modulo $2m+1$. Their absolute values start at $m,m+1$, with only $+m$ at the first value. A spherical harmonic is the restriction of a homogeneous harmonic polynomial. Degree less than $m$ is impossible and at degree $m$ the only possibility is a multiple of $(x_1+i x_2)^m$, by writing monomials in $x_1\pm i x_2$ and $y$. Separation in the ball gives eigenvalues $j_{\nu+l,q}^2/R^2$ for spherical degree $l$ and positive radial index $q$. First zeros increase strictly with order by the radial Rayleigh quotient. Also $j_{\nu+m,2}>j_{\nu+m+1,1}$, by applying Rolle's theorem to $t^{-\alpha}J_\alpha(t)$ between its first two zeros, using derivative $-t^{-\alpha}J_{\alpha+1}(t)$ for $\alpha=\nu+m$. This proves the count.

The trial space therefore requires

$$
                kR\ge j_{\nu+m+1,1}>j_{\nu+N/2,1},
$$

contrary to (2). This proves the two-wave result. The simpler sufficient bound follows also directly from the angular energy in Section 1, which gives $j_{\nu+N/2,1}\ge N/2$ by the radial Rayleigh quotient. $\square$

The [finite checks](check_odd_rotations.py) enumerate possible ownership masks through order 19, check the projection signs and verify the numerical example with rational arithmetic.

**What worked.** When two consecutive rotations both miss an exposed patch, the unbounded common exterior reaches across that patch. This supplies an entire nonzero component shared by those two fields. The small rotation forces it to be invariant or disjoint from its image, and both options contradict the construction. The resulting majority of owners makes all exposed surfaces disjoint.

**What remains.** The majority step uses odd order. At even order the owners could alternate. The second measurement must move under the rotation. An arbitrary first pattern need not have a qualifying rotational symmetry, so the unrestricted two-wave question requires a further argument.
