# An exact interior test for two prescribed plane waves

Let $D_1,D_2$ be **distinct** bounded nonempty open sound-soft obstacles in $\mathbb R^n$, $n\ge2$, with $C^2$ boundaries and connected exteriors $E_i=\mathbb R^n\setminus\overline{D_i}$. Fix $k>0$. A match at $d$ means equality of the complete complex far fields for incidence $e_d(x)=\exp(ikd\cdot x)$.

We give an equivalence for a fixed pair. If there is no shared exposed component, all the matching directions, including their signs, can be found by an interior eigenspace calculation, free-space single layers and finite matrices. No angular search or exterior scattering solution is needed in this case. For a common exterior array, the only exterior scattering problems in the test are for that array alone. The test allows intersections, bounded components of the joint fluid, and nonanalytic walls.

Here is the simplest version. Take $D_1=K\Subset W=D_2$ and put $C=W\setminus\overline K$. For each complex Dirichlet eigenfunction $f$ at $k^2$ in $C$, form
$$
             p_f(x)=\int_{\partial W}\Phi_k(x,y)
                            \partial_{\nu_W} f(y)\,dS_y,\qquad x\in W, \tag{1}
$$
where $(\Delta_x+k^2)\Phi_k(x,y)=-\delta_y$ and $\Phi_k$ is outgoing. The normal points out of $W$. Then
$$
                d\text{ matches}\quad\Longleftrightarrow\quad
                         e_d|_W\in\{p_f:f\in\ker(-\Delta_C^D-k^2)\}.  \tag{2}
$$
The map from the eigenspace to the restrictions in (1) is injective. For connected $W$ a nonzero combination $p$ of the columns in (1) satisfies
$$
                         \nabla p=ikd\,p                              \tag{3}
$$
if and only if it is a nonzero scalar multiple of the desired wave. Thus **two distinct real unit directions admitting (3) are necessary and sufficient for a two-wave counterexample with this pair of walls**. Section 4 gives a finite matrix test and treats disconnected sets. This is a criterion for the particular pair, without asserting the existence of such a pair. The regular inputs in [the four-dimensional annulus construction](two-prescribed-annulus.md) motivate (1). The point of the test is to distinguish them from actual plane waves.

## 1. Construction for general walls

Let $G$ be the unbounded component of $E_1\cap E_2$. Fill in its bounded complement by putting
$$
      B=\mathbb R^n\setminus\overline G,\qquad
      \Omega_i=B\cap E_i,\qquad
      \Sigma_i=\partial G\cap E_i .
$$
Thus $\Omega_i$ is the part of the $i$th fluid separated from infinity by the joint walls. It includes **all** bounded components of the joint fluid. At a point of $\Sigma_i$ the wall belongs to the other obstacle alone. On a small ball within $E_i$ the fluid side of that wall belongs to $G$ since it is connected and meets $G$. The other side belongs to $\Omega_i$.

Let $A$ be the union of the material components common to the two obstacles with an exterior collar in $G$. Take $A=\varnothing$ if there are none. Each obstacle is a finite union of solids with disjoint closures and connected individual boundaries. Indeed by separation, the connected unbounded exterior lies outside each closed connected boundary hypersurface, and each such surface bounds one filled material component. A shared component is separated from all other material of either obstacle. Its thin connected outer collar is therefore either in $G$ or disjoint from $G$. The exterior $E_A$ of $A$ is connected. Put $B_*=B\cap E_A$. This set is nonempty since the obstacles are different. Components common to both obstacles but hidden from $G$ stay in the interior calculation.

Use the spaces
$$
       X_i=\{f\in H^1_0(\Omega_i;\mathbb C):(\Delta+k^2)f=0\},
                       \qquad X=X_1\oplus X_2 .
$$
An empty open set contributes the zero space. These are finite dimensional by compactness of the Dirichlet embedding on bounded open sets, without boundary regularity of $\Omega_i$.

For $f=(f_1,f_2)\in X$ define a density $q_f$ on $\partial G$ by
$$
          q_f=\partial_{\nu_{\Omega_i}}f_i\text{ on }\Sigma_i,
          \qquad q_f=0\text{ elsewhere}.                            \tag{4}
$$
The derivative is from $\Omega_i$ towards $G$. Only smooth open patches occur in (4). The two sets $\Sigma_i$ are disjoint. Section 2 proves boundedness of the density even close to the ends of the patches.

Let $L_f$ denote the outgoing solution in $E_A$ of
$$
          (\Delta+k^2)L_f=-q_f\,dS,\qquad L_f|_{\partial A}=0.       \tag{5}
$$
Take the free-space single layer of $q_f$ and add its outgoing sound-soft correction for $A$. The density is supported away from $\overline A$. All layer integrals here are over parts of the two compact smooth boundaries, with a density set to zero on the unused parts. In particular these potentials are continuous and locally $H^1$ across the walls. For bounded densities continuity follows by the locally integrable singularity with uniform surface area bounds. Local $H^1$ also follows by the trace inequality and interior elliptic regularity since the source belongs locally to $H^{-1}$.

For an entire incident Helmholtz solution $p$ let $U_A(p)$ be the total field of $A$ alone, so $U_\varnothing(p)=p$. We use the outgoing condition on the correction, also for general $p$.

**Theorem.** The map $f\mapsto L_f|_{B_*}$ is injective, and
$$
 \boxed{\quad
   u_{D_1}^\infty(\cdot;p)=u_{D_2}^\infty(\cdot;p)
        \quad\Longleftrightarrow\quad
   U_A(p)|_{B_*}\in\mathcal H,\qquad
        \mathcal H=\{L_f|_{B_*}: f\in X\}.\quad}                   \tag{6}
$$
When the left side holds, the unique $f_i$ are the physical total fields restricted to $\Omega_i$. In particular the two prescribed waves match exactly when **both** background fields belong to the same space $\mathcal H$. Their two coefficient vectors can be different. For strictly nested walls with no shared material, $G=E_W$, $B=W$, $\Omega_1=C$, $\Omega_2=\varnothing$ and $\Sigma_1=\partial W$, which gives (1)–(2).

## 2. Normal derivatives and points of contact

We record two details needed for the equivalence. Write $\mathcal L=\Delta+k^2$.

**Bound on (4).** A Dirichlet eigenfunction in a bounded open set is bounded, for instance by the zero-extension Sobolev iteration in the weak equation. In detail for a real part $u$, testing at exponent $p\ge2$ gives
$$
     \|\nabla |u|^{p/2}\|_2^2
           \le k^2p^2\|u\|_p^p/(4(p-1)).
$$
One may first use the test $u\min(|u|,M)^{p-2}$ and pass to the limit. Apply the Sobolev inequality to the zero extension on a fixed ball with exponent $2\chi>2$, using the critical exponent when $n>2$. Iterating from $p=2$ to $p\chi$ gives a finite product of factors $(C(1+p))^{1/p}$.

Near $\partial D_i$ one has $|f_i(x)|\le C\operatorname{dist}(x,\partial D_i)$ in $\Omega_i$. To verify it, use a uniform interior tangent ball of $D_i$ of radius $r_0$ at a nearest point, centered at $b$. On $r_0<|x-b|<2r_0$ a positive multiple of $r_0^{-\gamma}-|x-b|^{-\gamma}$ with $\gamma>n-2$ has negative Laplacian bounded above by $-k^2\|f_i\|_\infty$ after increasing the multiplier. Make it strictly larger than $\|f_i\|_\infty$ near the outer sphere. Compare with both signs of each real component using the positive part of the difference as a test, admissible by $H^1_0$ approximation and nonnegativity of the barrier. The radial distance from the inner sphere is at most the distance to the chosen wall point.

At $y\in\Sigma_i$ take $\rho$ the smaller of a uniform chart radius and $\operatorname{dist}(y,\partial D_i)/4$. In $B_{2\rho}(y)$ the other smooth boundary bounds $\Omega_i$ on one side. The supremum bound there is $O(\rho)$ by the preceding estimate, with an enlarged constant at the fixed radius. Rescaled Dirichlet boundary gradient estimates on the uniform $C^2$ charts give $|\partial_{\nu_{\Omega_i}} f_i(y)|\le C$ as claimed.

Write $\widetilde f_i$ for zero extension. In the **open** set $E_i$, integration by parts on those charts gives
$$
               \mathcal L\widetilde f_i=-q_f\,dS|_{\Sigma_i}.        \tag{7}
$$
There is no assertion here about the derivative on the rest of $\partial\Omega_i$, which lies outside $E_i$.

**The exposed intersection.** Suppose the two fields agree in $G$ for a nonzero $p$. Define $V$ there by their common value and extend it by zero off $G$. It vanishes continuously on $\partial G$ since at least one wall is present at every such point. It is locally Lipschitz, using bounded physical gradients on compact sets up to the $C^2$ walls and the zero values at the ends of line segments in $G$. We claim that in $E_A$ its distribution $\mathcal L V$ has no mass on
$$
                     \partial G\cap\partial D_1\cap\partial D_2 .    \tag{8}
$$

First, $\mathcal L V$ is a measure with locally bounded density with respect to surface measure on the two walls. Indeed test it against a smooth compactly supported function multiplied by a cutoff equal to one within distance $\epsilon$ of the walls, supported within $2\epsilon$ and with gradient bounded by $C/\epsilon$. This does not change the pairing since $\mathcal L V$ is supported on the walls. In the weak equation the terms not differentiating the cutoff tend to zero. The remaining absolute value is bounded by a constant times the gradient bound for $V$ times the integral of the absolute test function over the walls, by the tubular coordinates and passage to the limit. This argument works locally with the local essential gradient bound.

Transverse intersections have zero surface measure. At a tangent point with the same material side, the small region above the two graphs belongs to $G$ by connectedness and exposure. The [tangent graph and common-patch argument, Section 2](../scratchpad/finitely-many.md) forces identity of the entire connected components, which then belong to $A$. That local argument uses a nonzero real part of a constant multiple of the total field and needs no particular incident term. The total cannot be zero on an open set since a nonzero entire incident field cannot be outgoing.

At a tangent point with opposite material sides, use a vertical axis normal to both walls there. Take points in $G$ approaching the contact. Each lies on a short vertical interval between the graphs, wholly in $G$ up to its two endpoints. Both endpoint values of the common field are zero. The integral of its vertical derivative over the interval is zero. Divide by the length and use continuity of the first physical gradient up to its own boundary. Its vertical derivative at the contact is zero, as are its tangential derivatives by the boundary condition. The local essential gradient bound for $V$ thus tends to zero there. The preceding measure estimate gives zero density on this set, for instance by covering it for each $\delta>0$ with countably many charts having gradient bound below $\delta$. This proves the claim about (8).

## 3. Proof of the theorem

Suppose first that the far fields agree. Rellich's lemma and continuation give equality in $G$. Set $f_i$ equal to the total field on $\Omega_i$. Its trace is zero everywhere on the boundary, by the native boundary condition and continuity from $G$. The restrictions belong to $H^1_0(\Omega_i)$ even for irregular boundaries. For each real component $v$ use $(v-t)_+-(-v-t)_+$ with compact support and send $t$ to zero in $H^1$. Thus $f\in X$.

On $\Sigma_i$, $V+\widetilde f_i$ is the smooth physical total in a neighborhood in $E_i$. By (7) and the claim about (8) we obtain in $E_A$
$$
                             \mathcal L V=q_f\,dS .
$$
Also $V$ vanishes on $\partial A$ and $V-p$ is outgoing at infinity. Uniqueness for the outgoing problem on the smooth background exterior gives
$$
                               V=U_A(p)-L_f.                           \tag{9}
$$
Inside $B_*$ the left side is zero, proving necessity. For $p=0$ necessity is immediate.

Conversely, given the right side of (6), define $V$ by (9) in $E_A$. It vanishes in $B_*$ and is continuous up to the walls. In $E_i$ put
$$
                              U_i=V+\widetilde f_i .                   \tag{10}
$$
The right-hand sides of the two distributional equations cancel there by (5) and (7), since the only part of the source inside $E_i$ is $\Sigma_i$. Thus $U_i$ solves the homogeneous Helmholtz equation in **all** of $E_i$. Its trace on $\partial D_i$ is zero. Indeed $\widetilde f_i$ has zero trace by zero extension from $H^1_0(\Omega_i)$, and $V$ is zero on the shared background wall and in the open material $D_i$ off $\overline A$, hence on the rest of the wall by continuity. Finally $U_i-p$ is outgoing near infinity. These are the physical solutions by uniqueness in the two smooth exteriors, and they coincide in $G$ by (10). This proves sufficiency. If $L_f|_{B_*}=0$, take $p=0$ in the converse. Both physical fields vanish, so (10) on $\Omega_i$ gives $f_i=0$. This proves injectivity.

The proof needs no boundary value problem on the potentially nonsmooth boundary of $G$. The cancellation takes place on smooth open patches strictly inside each individual exterior.

## 4. Finite matrices and recovery of the directions

Write $h=\dim_{\mathbb C} X$. If $h=0$ no direction matches, since $U_A(e_d)$ cannot vanish on an open ball. Otherwise let $p_1,\ldots,p_h$ be the images of a basis under (5), restricted to $B_*$. They lie in $H^1(B_*)$ and are independent. With the $L^2(B_*)$ inner product conjugate linear in the first argument, form
$$
  M_{ab}=\langle p_a,p_b\rangle,\quad
  b_a(d)=\langle p_a,U_A(e_d)\rangle,\qquad
  R(d)=\|U_A(e_d)\|^2-b(d)^*M^{-1}b(d).                              \tag{11}
$$
The matrix $M$ is positive definite and $R(d)$ is the squared distance to $\mathcal H$. Test $R(d_1)=R(d_2)=0$ for the two prescribed directions. This uses no derivatives of the incident field. The values are exact mathematical equalities. A small computed residual alone cannot prove a match.

For $A=\varnothing$ the list of **all** possible directions can be extracted by finite linear algebra followed by at most $h$ tests in (11). For $j=1,\ldots,n$ form
$$
        (T_j)_{ab}=\frac{1}{ik}\sum_{c=1}^h
                  (M^{-1})_{ac}\langle p_c,\partial_jp_b\rangle .    \tag{12}
$$
If $e_d=\sum_b v_b p_b$ in $B_*$, then $T_j v=d_j v$ for every $j$, where here $d_j$ denotes the $j$th coordinate of $d$. Compute the joint eigenvalue tuples by successively intersecting the eigenspaces of the individual matrices. No commutation is assumed. There are at most $h$ distinct tuples, since a linear combination of the matrices with coefficients separating a finite list of distinct tuples has that many distinct eigenvalues. Keep the real unit tuples and check (11) for each. This last step removes false positives from projection and takes care of the relative amplitudes on disconnected components. All remaining tuples are exactly the matching directions.

If $B_*$ is connected and $A=\varnothing$, there is also a test polynomial in the direction. Form the Gram matrix
$$
 N_{ab}(d)=\sum_{j=1}^n
   \langle(\partial_j-ikd_j)p_a,(\partial_j-ikd_j)p_b\rangle .       \tag{13}
$$
For $|d|=1$ its entries are affine functions of the real coordinates, using $\sum d_j^2=1$. The determinant has degree at most $h$ on the sphere. Its zero set there is exactly the desired set. Indeed a nonzero kernel vector gives a nonzero function $p$ for which $e^{-ikd\cdot x}p(x)$ has zero weak gradient, so it is constant on this connected set. The converse follows from (6). In a disconnected set these constants need not agree. Using only (13) there could give spurious directions.

**What worked.** The two interior eigenspaces supply the jumps on all wall patches accessible from infinity. Their contributions cancel exactly when the fields are assembled in the individual smooth exteriors. Strict nesting reduces the test to the outer normal traces in (1), and (12) recovers all candidate directions without solving an exterior problem when $A$ is empty.

**Where this stops.** The finite matrices depend on the actual walls and exact eigenspaces. The proof neither rules out two zeros of (11) for every admissible geometry nor constructs a geometry attaining them. The case with a shared exposed component uses the background solution for $A$ in (5) and (11).

[Checks](check_interior_direction_test.py) test the layer sign on a spherical shell, the two opposite directions, and both reasons for a final membership test in (11).
