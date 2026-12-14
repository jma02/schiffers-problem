# Only finitely many accumulation points of the exceptional incident directions

Fix $k>0$ and a bounded nonempty planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior. Write solids as closed sets. For an admissible $K\ne D$ put
$$
     A_K=\{d\in S^1:\ u_K^\infty(\hat x,d)=u_D^\infty(\hat x,d)
                                      \text{ for all }\hat x\in S^1\},
     \qquad A=\bigcup_{K\ne D}A_K .
$$
There is no bound on the sizes or numbers of components of the competitors. A limit point of a set is a limit of a sequence of distinct members. It need not belong to the set.

**Theorem 1.** The set $A$ has only finitely many limit points. Consequently for every $\epsilon>0$ there are only finitely many exceptional directions outside the $\epsilon$-neighborhoods of those points.

This strengthens the [countability theorem](../scratchpad2/countable-planar-angular-exceptions.md). In particular, except for finitely many choices of starting direction $d$, there is an $\eta(d)>0$ such that **every** rotation of $d$ by an angle $0<|\theta|<\eta(d)$ identifies $D$ by one wave.

**Theorem 2.** Let $\mathcal B$ be the set of ordered pairs of distinct directions for which **one and the same** $K\ne D$ matches both full complex patterns. Just finitely many points of $S^1\times S^1$ can be limits of distinct elements of $\mathcal B$, even counting possible limits on the diagonal. More precisely, there are finite sets $F_i\subset S^1$, one for each component of $D$, such that
$$
                   \mathcal B'\ \subseteq\ \bigcup_i F_i\times F_i .
                                                               \tag{1}
$$
Here the prime denotes the set of limit points. For a diagonal limit $(d,d)$ there is an additional double-zero condition in Section 4.

In particular, apart from **finitely many relative rotations** $R\in SO(2)$, there are only finitely many $d$ for which $(d,Rd)$ fails. On any compact set of relative rotations avoiding that finite set there are only finitely many failing pairs in total. These are statements about pairs chosen before either measurement. We fix $D,k$ throughout. The finite sets may depend on them. The theorem does not guarantee uniqueness at an individual prescribed pair.

## 1. Reduction to one changed component

By the [exterior angular theorem, Section 2](../scratchpad/soft-angular-exceptional-rivals.md), only finitely many incident directions admit a match protruding outside $D$. For a contained match, a component $D_i$ of $D$ is either unchanged or the material in $D_i$ is strictly inside it, possibly empty, by [same-side contact](../scratchpad/cusp.md). In the latter case the true wall $\partial D_i$ is real analytic. Indeed the matching total field is analytic across it and vanishes there. The zero arcs of a nonzero real phase have distinct tangents at each critical zero by the leading harmonic polynomial, and a regular wall must follow a single analytic branch.

Fix a component $D_i$ and let $A_i$ consist of the directions with a contained match changing $D_i$. In discussing $A_i$ we may restore all the other components to those of $D$. Use the matching field in the fluid in $D_i$ and the true field in the exterior of $D$. Their values and derivatives agree along the rim by equality outside and regularity. The restored obstacle has connected exterior. Indeed a fluid point inside $D_i$ can reach the rim by following a path to infinity in the original rival's exterior up to first exit, and from the rim the original exterior of $D$ is accessible. Restoration works simultaneously for any number of matched directions.

Assume $A_i$ is infinite. Choose distinct $d_j\in A_i$ converging to $d_*$ and restored rivals $K_j$. We will use this sequence only to choose **one path**. Once chosen, it applies to every member of $A_i$.

## 2. A path and an angular function

Here are the ingredients from the earlier continuation arguments. We specify how the path is obtained since the [earlier finiteness theorem](../scratchpad2/bounded-count-angular-finiteness.md) assumed a bound on the number of components. We use only the part of that proof **before** grouping the contacts by component.

Write $E=\mathbb C\setminus D$ and $E^*=\{\bar z:z\in E\}$. In the independent complex coordinates $z=x_1+ix_2,w=x_1-ix_2$, near the chosen rim write its complexified equation as $z=Z(w)$, with $Z(w)=\bar w$ on the conjugate rim. The following data exist.

* There is a simple smooth path $w(t)$, $0\le t\le b<\infty$, starting on the conjugate rim and thereafter in $E^*$. The rim germ continues along it for $t<b$ with $Z'\ne0$. The physical path $z(t)=Z(w(t))$ stays in $\operatorname{int}D_i$ for $0<t<b$ and has finite length and a limit $z_b\in\operatorname{int}D_i$. Write $w_b=w(b)$.
* Each compact initial part $0\le t\le s<b$ of the physical path is free of $K_j$ for all sufficiently large $j$. There are material points of $K_j$ tending to $z_b$.
* For every incidence $e\in S^1$ the true total continued along the physical path has a value $T_t(e)$ for $t<b$, extending continuously as a function of $t$ up to $b$. The endpoint is defined by a limit, with no assumption of a spatial germ at $b$. The angular functions extend holomorphically in the complex angle, locally uniformly with all angle derivatives up to $b$. For every $0<t\le b$, including the terminal point,
$$
                              T_t\not\equiv0.                    \tag{2}
$$
  On each preterminal chart these are jointly analytic spatial and angular continuations from the exterior with the finite angular order used in the [angular trace theorem, Section 1](../scratchpad/soft-angular-exceptional-rivals.md).

**How to choose the path.** The [uniform collar argument, Section 1](../scratchpad2/rough-angular-limit-chart.md) gives a fixed positive clearance of $K_j\cap D_i$ from the rim after deleting finitely many directions. It uses only angular finiteness of spatial zero arcs in an analytic reflection collar. In particular it does not use a component count. Pass to a Hausdorff limit $L$ of the material in $D_i$, taking the empty case separately if necessary. Use the part of $\operatorname{int}D_i\setminus L$ accessible from the rim.

Take a strip of disjoint exterior paths in $E^*$, initially transverse to the rim and eventually straight rays in a narrow sector of maximal growth of the $w$ exponential at $d_*$. Follow $Z$ as long as it is regular and in this open fluid. Every compact initial part of a reached path avoids all late $K_j$. The [characteristic formulas and pole argument, Sections 2–3](../scratchpad2/countable-planar-angular-exceptions.md) therefore give injectivity on the reached strip and (2). Specifically the same physical point on two paths would give identical continued values at infinitely many $d_j$, hence identical angular functions. Their reflected point source singularities distinguish their different free endpoints. The same pole test gives (2) at a convergent finite endpoint. A finite return to the rim is impossible, since an entire such path would be free for late members and its terminal value would vanish at all those $d_j$.

For precision on the continuity statement, with $p=k^2/4$ and $J(s,t)=\sum_{n\ge0}(-pst)^n/(n!)^2$ the first integral in the terminal value is
$$
       -\int_{w(0)}^{w(t)}
             \mu_e(v)J(z(t)-Z(v),\overline{z(t)}-v)\,dv .
$$
The other integral uses the conjugated path and the other characteristic derivative as in (2) of the cited formulas. Differentiating their equation (1) for the anchored exterior edge determines $\mu_e$ by an integral equation with diagonal coefficient one. On the finite path its kernel is bounded, since it uses values of $Z$ and no derivatives of $Z$. Ordered iteration gives a uniformly bounded linear operation on the edge data in $C^1$, uniformly through the terminal endpoint. The exterior edge data depend holomorphically on the complex angle. This proves the asserted convergence, also for derivatives by Cauchy's formula.

It remains to justify the finite stop. Injectivity gives $\int |Z'|^2\le |D_i|$ on the reached strip. Thus almost every path has finite physical length up to any finite stop by Fubini and Cauchy–Schwarz. Exclude the countably many labels meeting projected critical or singular values of the individual $K_j$ zero curves on their product covers. A stop with limit in the open fluid would extend using any sufficiently late $K_j$, since it misses the entire closed path. This is [Section 1 of the bounded-count proof](../scratchpad2/bounded-count-angular-finiteness.md), which works with arbitrary compact $L$.

For convenience we recall why the proof of Sections 2–3 there gives a positive-measure set of finite stops **regardless of the number of components**. If almost every label reached infinity, almost every final ray would satisfy $\int^\infty s|(d/ds)Z(se^{i\theta})|^2\,ds<\infty$. The large-ray calculation (2)–(6) there uses just this estimate, the bounded values of $Z$, and the original exterior edge data. It gives arbitrarily many disjoint compact tracks from the rim, in rim order, with endpoints of alternating signs at one high level for $\Re T(d_*)$. More precisely the positive endpoints exceed $H$, avoiding values below $-H/2$ on their incoming tracks, and conversely for negative endpoints, with strict margins. The calculation selects finitely many ray angles with rationally independent phase slopes and then a common large logarithmic size of the incident terms. The area estimate controls their phase errors on the final portions of the rays. For that fixed finite collection of tracks the inequalities pass to the actual fields at $d_j$ for all sufficiently large $j$.

The number of components of either strict superlevel set at height $H/2$ reaching height $H$ is uniformly bounded in the shell. Here use $\Re U_j$ and $-\Re U_j$ for the actual rival total $U_j$. On such a component with maximum $P\ge H$, the function above level $H/2$ is bounded above by the enclosing disk Green potential of $k^2 P$ times the component indicator, since the field is zero on the shell boundary. The disk Green integral over a set of area $a$ is $O(a(1+|\log a|))$ for small $a$, forcing a fixed minimum area. With enough tracks two positive-negative pairs have identical ordered component labels. Joining the positive endpoints through their high component and the negative ones through theirs gives disjoint connections between alternating rim points, impossible in the Jordan disk. This argument counts high-value regions of the field, with no count of solid components. Hence we can choose a finite stop. Its physical endpoint belongs to $L$ by the preceding exclusions. This proves all three path properties and also rules out an empty limit in this construction.

## 3. Every competitor changing the component meets the same path

The path just chosen from the sequence $K_j$ is now fixed. We claim that
$$
   K\cap\{z(t):0<t\le b\}\ne\varnothing
   \quad\text{for every contained match changing }D_i,
                                                               \tag{3}
$$
whatever the matching direction. The assertion includes competitors that do not occur in the sequence.

We first record why the arriving graph cannot have a finite analytic parametrization at the terminal pair. Suppose its tail is carried by a local analytic curve germ there, nonconstant in both coordinates. Resolve a branch, with
$$
                z=z_b+\lambda^m,\qquad w=W(\lambda),\qquad
                  W(0)=w_b,\quad m\ge1.                         \tag{4}
$$
The continuation formulas of Section 2 then extend the full angular family analytically to the real two-dimensional parameter disk in $\lambda$, including the center, with the finite angular growth bound on complex spatial neighborhoods. Indeed use a fixed earlier history up to the terminal chart, and then solve the same integral equation with the holomorphic differential $W'(\lambda)d\lambda$ on the final part, and its conjugate on the other part. There is no division by $W'$ or by $dz/d\lambda$. This is the [finite normalization argument, Section 5](../scratchpad2/countable-planar-angular-exceptions.md). By (2) one angle has nonzero value at the center and throughout a smaller disk.

Only finitely many angles can support a spatial zero arc in a sufficiently small such disk, including arcs near the center. Away from the center the lifted spatial projection is regular and connected to the original exterior by the chosen continuation and paths in the punctured disk. Thus the real analytic zero set in position and angle has dimension at most one there by the angular trace theorem. At the center its angle fiber is finite by (2). The joint real analytic set on a compact smaller disk times the angle circle therefore has dimension at most one. A finite subanalytic stratification respecting the projection rank gives only finitely many angles with a positive-dimensional fiber.

But a fixed preterminal point in that projected disk is accessible to all sufficiently late $K_j$, by compact avoidance. Each such $K_j$ has material points arbitrarily close to $z_b$ as $j$ increases. Join the fixed point to a nearby material interior point in the disk by a path missing $z_b$, and stop at first contact with $K_j$. Lift the path in (4) from the arriving branch. Near the contact the free side of the $C^2$ wall is locally connected, so by continuation and the boundary condition the lifted field at $d_j$ has a zero arc there. The disk and starting point can first be chosen strictly inside the projection of the smaller parameter disk. Neither the lift nor the wall chart has to be uniform in $j$. The infinitely many distinct angles contradict the finiteness just proved.

Now if some $K$ in (3) missed the closed path, its own field at a matching direction would furnish the forbidden analytic curve. Indeed $z(t)$ is then free for $K$, and $\overline{w(t)}$ is free too, since it lies outside $D$ after the start and the changed rim is clear at the start. The physical $K$-field vanishes on the rim by the matching condition. Complexify one real phase and continue its zero identity on the graph along this pair of paths. Its compact boundary layer is holomorphic on a full product near the terminal pair on the arriving determination. Neither characteristic fiber can vanish identically, since going to infinity in the other coordinate gives incident cosine growth exponential in the radius on a suitable ray, against layer growth at most exponential in its square root. The local analytic zero branches therefore give (4), the tail selecting a single branch after shrinking. This contradiction proves (3).

For any such $K$ and any matching direction $e$, write $s(K)$ for the first contact time in (3). Until then the physical field of $K$ agrees with the continuation from the exterior. By taking a limit from this side,
$$
                            T_{s(K)}(e)=0.                        \tag{5}
$$
The time depends on the material alone and works for **all** directions matched by that material.

For each $s<b$ only finitely many directions can have any such first contact at time at most $s$. Near the rim this follows from the uniform collar argument of Section 2, with finitely many exceptional directions. The remaining compact part of the path has a finite cover by regular spatial continuation charts, with no point of the path an all-incidence zero by (2). Shrink the individual charts so some incidence stays nonzero throughout each. At first contact the continued total has a zero arc on the smooth wall of $K$, by the same local free-side argument as above. The angular trace theorem in the finitely many charts gives the assertion.

## 4. Taking limits of directions and of pairs

For any sequence of distinct directions $e_j\in A_i$ and **any** choices of corresponding rivals, the preceding compact-prefix finiteness forces $s(K(e_j))\to b$. Equation (5) and continuity now imply
$$
                   A_i'\subseteq F_i:=\{e\in S^1:T_b(e)=0\}.
                                                               \tag{6}
$$
The right side is finite by (2) and angular analyticity. If $A_i$ was finite to begin with, use $F_i=\varnothing$. There are only finitely many components, and the protruding exceptions are finite. Thus $A'$ is finite. The compact complement of any neighborhoods of these limit points can contain only finitely many members of $A$. This proves Theorem 1.

For a fixed direction there are only [finitely many matching obstacles](../scratchpad/finitely-many.md). Each distinct obstacle matches at only finitely many directions. For example, use a fixed nonempty region of disagreement as in the [independence argument](two-prescribed-eigenspaces.md). The total fields for distinct directions give independent **complex** Dirichlet eigenfunctions there. A complex relation would continue to infinity and give a sum of distinct plane waves tending to zero, which is impossible by averaging on a ray with distinct projected frequencies. The eigenspace is finite dimensional. Consequently every row and every column of $\mathcal B$ is finite.

In a convergent sequence of distinct failing pairs take a subsequence with both coordinate sequences individually distinct. Discard the finitely many protruding directions. One changed component occurs on a further subsequence. Both limits are therefore in its $F_i$ by (6), proving (1). For a fixed rotation $R$, any accumulation point of failures must give $e,Re\in F_i$ for some $i$. There are only finitely many such rotations since an ordered pair of unit vectors specifies a unique planar rotation. Compactness gives both rotation conclusions of Theorem 2.

There is more information when both directions converge to the same $e$. In a local angle coordinate $\theta$ write $T_s(\theta)=T_s((\cos\theta,\sin\theta))$. By (5) at the **same time** $s_j$ for both directions,
$$
     0=\frac{T_{s_j}(\theta_j)-T_{s_j}(\varphi_j)}
                   {\theta_j-\varphi_j}
          \ \longrightarrow\ \partial_\theta T_b(\theta).
$$
Thus the limiting direction is at least a double zero of the complex angular function. The argument uses uniform convergence of the angle derivatives, and works for complex values by integrating the derivative over the interval. In particular, if the selected terminal functions for the infinite $A_i$ all have only simple real zeros, there is a positive minimum separation for failing pairs. Multiple zeros have not been excluded.

**What changed.** Counting how many of the chosen paths end on the same material component would require a bound on the number of components. Instead one fixed path tests every rival changing $D_i$. A rival missing it would continue the graph for the original sequence, and a rival meeting it early is detected in finitely many angular charts. This is why (6) holds even for rivals unrelated to the sequence that supplied the path.

**Limit.** A finite set of possible limit points need not make the exceptional set finite. Even an isolated failing pair would contradict unrestricted two-wave uniqueness. These proofs neither produce such a pair nor exclude it.
