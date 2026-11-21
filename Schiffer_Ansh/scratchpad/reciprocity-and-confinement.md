# What one far-field pattern forces

## Experiment 1. Can reciprocity and energy conservation generate more incidence directions?

Work on $L^2(S^{N-1})$ with normalized surface measure. Let $\psi=1$ and $\phi(\omega)=\sqrt{N}\,v\cdot\omega$, where $v$ is a unit vector orthogonal to the incident direction $d$. These are orthonormal real functions. Denote the orthogonal projection onto a unit vector $h$ by $P_h$. Choose real $\alpha,\beta$ neither of which is a multiple of $2\pi$. Consider the two operators

$$
S_1=I+(e^{i\alpha}-1)P_\psi,\qquad
S_2=S_1+(e^{i\beta}-1)P_\phi.
$$

Both are unitary, as can be checked directly on the two modes and their common orthogonal complement. The kernels $K_j$ of $S_j-I$ are analytic and satisfy acoustic reciprocity $K_j(\omega,\theta)=K_j(-\theta,-\omega)$. They agree on the whole incident column at $d$, with the same **nonzero** value $e^{i\alpha}-1$. They differ, for instance, at $(v,v)$. Multiplication of both kernels by the same fixed far-field normalization constant preserves the equality and reciprocity. In a scattering normalization, unitarity supplies the corresponding optical-theorem identity.

**What worked.** This is an exact counterexample to deducing all other columns from one column by these structural identities. It even preserves the reverse column at $-d$. **What failed.** The construction supplies abstract operators. Realization by two sound-soft or sound-hard obstacles is a separate constraint, so this gives no counterexample to Problem 1.

## Experiment 2. Can an equivalent obstacle escape arbitrarily far?

Fix one actual nonempty obstacle $D$, its total field $u=e^{ikx\cdot d}+w$, and one fixed $k,d$. Bounds below do not use any size restriction on a competitor $D'$. Choose the origin arbitrarily and take $R$ large enough that $\overline D\subset B_R$.

**Dirichlet.** Increase $R$ until $|w(x)|<1$ everywhere at $|x|\ge R$. Every equal-data obstacle then satisfies $\overline{D'}\subset B_R$. If it reached radius $r\ge R$, choose a point $p$ of maximum radius. The radial ray beyond $p$ is in the common unbounded exterior. At its endpoint the fixed field would have to vanish by continuity and the boundary condition of $D'$. Its incident part has modulus 1.

**Neumann.** Take an orthonormal basis $v_1,\ldots,v_N$ such that $|d\cdot v_j|=1/\sqrt N$ for every $j$. This is possible by rotating a basis so that its normalized sum is $d$. Increase $R$ until $|\nabla w(x)|<k/\sqrt N$ for $|x|\ge R$, using the differentiated outgoing expansion. Every equal-data obstacle then lies in the oriented cube $|x\cdot v_j|<R$ for all $j$. If a support maximum in direction $v=\pm v_j$ were at least $R$, take an attaining point $p$. The ray $p+t v$, $t>0$, stays outside both closed obstacles. Near $p$, the fixed field is regular and agrees with the other field on the exposed exterior side. The exterior unit normal of $D'$ at $p$ is $v$, so its boundary condition gives

$$
k|d\cdot v|=|\partial_v e^{ikp\cdot d}|=|\partial_v w(p)|<k/\sqrt N,
$$

a contradiction. The cube is contained in the ball of radius $\sqrt N R$.

**What worked.** At each fixed $k,d$, all competitors for a given physical field share a finite enclosure determined by that field. Oblique support directions handle hard obstacles even if they protrude nearly perpendicular to incidence. **What failed.** Decay by itself gives no reason for $kR$ to be small. Moreover the Neumann Laplacian lacks Dirichlet domain monotonicity, so putting the hard candidates in one cube does not furnish a lower bound on their first positive disagreement eigenvalue.

## Experiment 3. Can a geometric symmetry generate extra incident directions?

For two three-dimensional sound-soft candidates invariant under rotations around the same line, choose the origin on that line. Rotational covariance gives $F_j(Q\omega,Qd)=F_j(\omega,d)$ for every such rotation $Q$. Equality of one whole incident column thus gives equality for each incident direction $Qd$. Off-axis incidence supplies infinitely many distinct directions, sufficient by Schiffer's finite-multiplicity argument on a Dirichlet discrepancy component. This is an established geometric use of a single measurement. [Borges and Lai](https://doi.org/10.1088/1361-6420/abac9b)

**What worked.** The same rotation is an exact symmetry of both physical forward problems, so each inferred column is justified. **Where it stops.** Axial incidence has a one-point orbit. Independent rotations of two unrestricted unknown obstacles do not generate additional data about the original pair.
