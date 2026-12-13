# A restriction on varying the obstacle while keeping a zero wall for plane waves

Suppose a plane-wave total field vanishes along a second wall in the fluid. Can we keep such a wall after adding many small sound-soft components elsewhere, allowing both the original obstacle and the second wall to move? We give a necessary condition in the plane. It applies to the two prescribed waves separately with the **same limiting measure** of the added material.

Here is one consequence. If the limiting zero wall is a closed analytic curve bounding $W$, and $k^2$ is not a Dirichlet eigenvalue of $W$, then the perturbations specified below are impossible. If the multiplicity is $h$, at most $h$ disjoint regions of the indicated kind can work, under the joint connectedness condition below. Neither obstacle needs to be circular. There is an access assumption on the continuation of the zero arc, and the added material must have capacity tending to zero.

## 1. Hypotheses and conclusions

Fix $k>0$ and distinct prescribed unit directions $d_1,d_2$ in the plane, including the case $d_2=-d_1$. The result also holds for a single direction. Write $D$ for a bounded sound-soft obstacle with $C^2$ boundary and connected exterior $E$. For each direction let

$$
 u_l(x)=e^{ik d_l\cdot x}+u_l^s(x),\qquad
 U_l=(\Re u_l,\Im u_l)^T,\qquad l=1,2 ,
$$

where $u_l^s$ is outgoing. Suppose the total fields vanish on a regular analytic arc $\Gamma\subset E$. This occurs, for example, on an exposed arc of a matching competitor strictly in $E$. Write $v=S(z)$ for the holomorphic equation of this arc in the independent variables $z=x_1+ix_2,\ v=x_1-ix_2$. Thus $S(z)=\bar z$ on the arc. The vectors $U_l$ are continued by complexifying their real components separately.

Let $J\subset E$ be compact with connected complement in the plane, disjoint from the marked arc. Assume the limiting fields have no simultaneous zero on $J$, that is,

$$
                         \sum_l |u_l(x)|^2>0\qquad(x\in J).
\tag{1}
$$

We use the following path condition at a point $z_0\in\Gamma$. Continue the germ $S$ around a fixed closed piecewise smooth path starting and ending at $z_0$, returning to the same germ. Along the path $z,\overline{S(z)}$ stay in $E\setminus J$ and $(U_l)_v(z,S(z))$ is a nonzero vector for each $l$. For a point $\xi$ define

$$
 m(\xi)=\operatorname{wind}(z,\xi)+\operatorname{wind}(S(z),\bar\xi).
$$

Require $m=0$ on $\overline D$ and $m=1$ on $J$. Both windings use the continued path, without conjugating its direction. Reversal permits the common value $-1$ instead. This condition allows, for example, an excursion from the arc to a small loop enclosing $J$ in the $z$ plane, when the reflected loop misses and winds zero times about the conjugate sources. The access is needed only for the limiting wall.

Let $D_j\to D$ in $C^2$ boundary charts. In addition to $D_j$ insert nonempty finite unions $B_j$ of $C^2$ solids with disjoint closures away from $\overline D_j$, with connected total exterior. Suppose $\sup_{x\in B_j}\operatorname{dist}(x,J)\to0$. In a fixed bounded smooth open neighborhood $G$ of $J$ compactly contained in $E$ assume

$$
 C_j=\min_{c\in H^1_0(G;\mathbb R),\ c=1\ {\rm on}\ B_j}
                   \int_G(|\nabla c|^2+c^2)\ \longrightarrow\ 0.
\tag{2}
$$

This permits unbounded component counts. For instance if the solids can be covered by disks with radii $r_{q,j}<1/2$ centered near $J$ and $\sum_q|\log r_{q,j}|^{-1}\to0$, take the maximum of logarithmic cutoffs equal to one on each disk and zero outside the disk of radius $\sqrt{r_{q,j}}$ about the same center. Their energies are $O(1/|\log r_{q,j}|)$, and the energy of a maximum is bounded by their sum.

Suppose the total fields for $D_j\cup B_j$ at the same plane waves all vanish on arcs having points tending to $z_0$. The arcs can be parts of changing competitors. For example, equality of the far fields gives the zero condition on any arc of a competitor in the fluid and on the frontier of the unbounded common exterior. There is no rate requirement on their motion or on $D_j\to D$.

**Theorem.** There exists a positive probability measure $\mu$ supported on $J$ such that all four real entire Helmholtz solutions given by the entries of

$$
                 M_l(x)=\int_J J_0(k|x-\xi|)U_l(\xi)\,d\mu(\xi)
\tag{3}
$$

vanish on $\Gamma$. Their real span has dimension exactly

$$
            r=\dim_{\mathbb R}\operatorname{span}
                 \{(U_1(\xi),U_2(\xi)):\xi\in\operatorname{supp}\mu\}
                 \ \ge1
\tag{4}
$$

where the two columns in parentheses are stacked into a single vector in $\mathbb R^4$. In the one-wave case use just the two entries of $U_1$. Thus if no nonzero entire Helmholtz solution vanishes on the arc, no sequence as above exists.

**Corollary.** If $\Gamma$ is part of a connected closed real analytic simple curve $\partial W$, then $r$ is at most the real Dirichlet multiplicity of $k^2$ on $W$, taken as zero if it is not an eigenvalue. For any finite collection of pairwise disjoint compact sets $J_1,\ldots,J_q$ satisfying the hypotheses for the same limiting data and arc, suppose the complement of their union is connected. Even if each set has its **own** perturbation sequence, the corresponding dimensions in (4) satisfy

$$
       q\le \sum_{a=1}^q r_a
                    \le \dim_{\mathbb R}\ker(-\Delta_W^D-k^2).
\tag{5}
$$

For two waves a measure with four independent evaluation vectors therefore needs at least multiplicity four on $W$ itself. There is no unconditional claim that these evaluation vectors have full rank.

## 2. What repeated continuation forces

We give the reduction from the [distributed-component argument](distributed-components-between-two-walls.md), Sections 4–5. Those two steps need only (2), the normal convergence of the main walls, and the indicated path. In particular the preceding spectral argument for obtaining (2) near a circular example is unnecessary here.

Let $c_j$ attain (2). Then $(-\Delta+1)c_j=C_j\mu_j$ in $G$ with $\mu_j$ a probability measure on $\overline B_j$. Indeed truncation gives the same minimizer under the inequality $c\ge1$ on $B_j$, so the first variation on nonnegative tests is nonnegative. The first variation vanishes on functions zero on $B_j$. Testing against a cutoff equal to one on $B_j$ yields mass $C_j$. Pass to a subsequence $\mu_j\to\mu$ weakly. This gives the same $\mu$ for all incident directions. The functions $c_j/\sqrt{C_j}$ tend weakly to zero in $H^1_0(G)$ by the equation and strongly in $L^2$ by compactness.

For each incidence denote the perturbed field extended through the added bodies by zero by $u_{l,j}$, the field of $D_j$ alone by $\widetilde u_{l,j}$, and their difference by $w_j$ with $l$ suppressed. Let $q_j=(\Delta+k^2)w_j$ in $G$ be the surface density of the physical normal derivative pointing into the fluid. For tests supported in $G$,

$$
 \langle q_j,\phi\rangle
      =-\int_G(\nabla w_j\cdot\nabla(c_j\phi)-k^2 w_j c_j\phi).
\tag{6}
$$

Here $c_j=1$ in trace on the added bodies. The estimate $\|w_j\|_{H^1(G)}=O(\sqrt{C_j})$ follows as in the linked proof. In detail, if the ratio becomes unbounded, divide by $\|w_j\|_{H^1(G)}$ along such a subsequence. The source of the normalized difference is $O(\sqrt{C_j})$ on bounded $C^1$ tests by (6). Its outgoing potential and the correction of this potential on $D_j$ therefore tend to zero away from $J$, in particular near $\partial G$. The estimate uses the fixed cutoff around $J$ and the uniform exterior solve for the main $C^2$ charts. A weak limit in $G$ solves the equation by (6) and vanishes near $\partial G$, hence is zero. The normalized differences thus converge strongly to zero in $L^2$. In the weak equation away from $B_j$ use the normalized conjugate of $w_j+c_j\widetilde u_{l,j}$ times a cutoff squared, equal to one near $J$. This test vanishes on the added bodies and the normalized correction tends to zero in $H^1$. The equation gives convergence of the normalized gradients to zero near $J$, contradicting norm one.

Consequently (6) differs from $-\int_G(\nabla c_j\cdot\nabla(w_j\phi)+c_j w_j\phi)$ by $o(C_j)$. Integrate the term $w_j\nabla c_j\cdot\nabla\phi$ by parts and use $\|c_j\|_{L^2}=o(\sqrt{C_j})$. Since $w_j+\widetilde u_{l,j}=0$ on $B_j$, the latter expression is $C_j\int\widetilde u_{l,j}\phi\,d\mu_j$. Thus the two real densities divided by $C_j$ converge against smooth tests to $U_l\mu$, uniformly for compact families of tests in $C^2$.

The physical Green formula now gives convergence of the complexified fields to $U_l$ on the first traversal near the graph. In fact the added potential tends to zero there by the preceding estimate, and the correction on the main walls converges by the combined layer representation. The fixed coordinate paths stay separated from the respective projections of all sources. With the squared distance $(z-\xi)(v-\bar\xi)$, the logarithmic change around the loop for each source is $2\pi i m(\xi)$. Thus the exact change $\Delta_{l,j}$ is entire in the two variables and

$$
                  \Delta_{l,j}/C_j\longrightarrow (i/2)M_l
\tag{7}
$$

locally uniformly with derivatives. This uses the logarithmic coefficient $-J_0/(4\pi)$ in the outgoing fundamental solution and the negative sign of the source potential. The same coefficient occurs in the conjugate physical kernel. The main-wall terms have zero change. In (7) the continuation of (3) uses the entire series in the squared distance.

After $s$ turns the field has changed by exactly $s\Delta_{l,j}$. For $0\le s C_j\le t_0$, $t_0$ sufficiently small, the zero of a scalar component with nonzero $v$ derivative stays simple on a finite chain along the graph. One may switch components from disk to disk. The physical arcs of zeros approaching the start make this a common zero by the identity theorem. Uniqueness of the selected simple root on overlaps and the same identity theorem continue the common zero, also at the end of each traversal. The bounds are uniform because (7) controls the total change on the chain. Taking $s=\lfloor t/C_j\rfloor$ yields, on a small starting disk,

$$
            (U_l+it M_l/2)(z,S_{l,t}(z))=0,\qquad S_{l,0}=S.
\tag{8}
$$

This holds first for $0\le t<t_0$, then for small complex $t$ by analytic dependence of the simple root. The argument needs no joint choice of the selected scalar components for different waves.

If $M_l$ does not vanish identically on the arc, differentiating (8) at a point of nonvanishing gives $\partial_t S_{l,t}|_0\ne0$. Hence the points of (8) fill an open set in the two complex coordinates. This implies $\det(U_l,M_l)=0$ identically there and, by continuation, on the physical exterior $E$.

## 3. The incident plane wave excludes proportionality

Fix this direction $d=d_l$ and write $M_l=(M_{l,1},M_{l,2})^T$. The asymptotics of (3) along $x=R e$ with $|e|=1$ are

$$
 \begin{aligned}
 M_{l,j}(Re)&=R^{-1/2}
   \big(A_j(e)e^{ikR}+\overline{A_j(e)}e^{-ikR}\big)+O(R^{-3/2}),\\
 A_j(e)&=\frac{e^{-i\pi/4}}{\sqrt{2\pi k}}
                 \int_J e^{-ik e\cdot\xi}U_{l,j}(\xi)\,d\mu(\xi).
 \end{aligned}
\tag{9}
$$

Here $j=1,2$ indexes the two real components only. This is the [large-argument expansion of $J_0$](https://dlmf.nist.gov/10.17.E3), with $|Re-\xi|=R-e\cdot\xi+O(R^{-1})$ uniformly on the compact support. The scattered contribution to $U_l$ is $O(R^{-1/2})$. If the determinant vanished on $E$, we would have

$$
       \sqrt R\big(\cos(kR e\cdot d) M_{l,2}(Re)
                   -\sin(kR e\cdot d) M_{l,1}(Re)\big)=o(1).
$$

For $0<|e\cdot d|<1$ the four frequencies $\pm k(1+e\cdot d)$ and $\pm k(1-e\cdot d)$ are distinct. The coefficients at the two positive frequencies are $(A_2+iA_1)/2$ and $(A_2-iA_1)/2$. Both vanish by averaging against the respective exponentials on long intervals. Thus $A_1=A_2=0$ for these $e$ and hence for all $e$ by continuity. The [circular integral formula](https://dlmf.nist.gov/10.9.E1)

$$
             J_0(k|x-\xi|)=\frac1{2\pi}\int_{S^1}
                                e^{ik e\cdot(x-\xi)}\,ds(e)
$$

would then give $M_l\equiv0$, contrary to the chosen nonvanishing on the arc. This proves the zero assertion of (3) for each incidence.

## 4. Independence between different locations

For the one-set rank assertion let $f$ be any real combination of the entries of all $U_l$. If the corresponding combination of (3) vanishes identically then (9) gives

$$
             \int_J e^{-ik e\cdot\xi} f(\xi)\,d\mu(\xi)=0
                                  \qquad (e\in S^1).
$$

This is, up to a nonzero factor, the far field of $w=\Phi_k*(f\mu)$ with $\Phi_k(x)=iH_0^{(1)}(k|x|)/4$. By Rellich uniqueness and connectedness, $w=0$ off $J$. Test $(\Delta+k^2)w=-f\mu$ with a smooth cutoff times $f$, equal to $f$ near $J$. The potential is supported on $J$ and $f$ solves the equation there, so $\int_J f^2\,d\mu=0$. Thus $f=0$ on the support. The converse is immediate. This identifies exactly the space of linear relations and proves (4).

With several disjoint sets, apply the same argument to a sum of such potentials with the corresponding real combinations $f_a$ and measures $\mu_a$. The sum vanishes off the union by the assumed connectedness. For each $a$ use a separate test equal to $f_a$ near $J_a$ and zero near the other sets. Thus every $f_a$ vanishes on its own support. The spaces of entire solutions furnished by the different sets are linearly independent of one another.

If the arc belongs to the indicated analytic closed curve, the solutions vanish on the whole curve by analytic continuation in the curve parameter. Restriction to $W$ is injective on entire solutions, and the restrictions are Dirichlet eigenfunctions or zero. This proves (5). $\square$

**What worked.** Following many turns gives the full family (8). For a plane wave, a nonzero field of the form (3) cannot remain parallel to the physical total field throughout the exterior. The remaining possibility requires entire solutions vanishing on the wall, with independent contributions from disjoint locations.

**What remains.** This is a restriction on perturbing an actual matching configuration. Its hypotheses do not follow merely from two matching far fields. In particular the loop, the smallness in (2), and nonvanishing on the possible locations in (1) are used. A fixed pair without such a perturbation is not excluded.
