# Symmetry required only of the surrounding material

Here is a two-wave exclusion in every space dimension $N\ge2$. The central obstacles in an experiment can both be asymmetric. The common material can have extremely small openings and an unbounded number of components. In the plane we give an example at a four-dimensional eigenspace of the limiting gap.

## 1. Statement

Fix $k>0$. Let $K\Subset W$ be bounded smooth domains, with $W\setminus\overline K$ connected. Suppose they are invariant under an orthogonal involution $S$, so $S^2=I$. Write
$$
  G=W\setminus\overline K,\qquad
  E=\{u\in H^1_0(G;\mathbb C):(\Delta+k^2)u=0\},\qquad
  E_\sigma=\{u\in E:u(Sx)=\sigma u(x)\},\quad \sigma=\pm1.
$$

Compare sound-soft obstacles
$$
                      K_n\cup C_n,\qquad W_n\cup C_n,             \tag{1}
$$
using closures for the solids. The central domains $K_n\Subset W_n$ tend to $K,W$, respectively, in the following sense. Points whose distance from the respective limiting boundary exceeds $\eta_n\downarrow0$ have the same membership in the moving and limiting domain. The common material $C_n$ is disjoint from $\overline W_n$ and
$$
                                  S C_n=C_n.
$$
Use admissible obstacles with $C^2$ boundaries and connected exteriors. We assume one of the following two geometric hypotheses.

* **A layer near a surface.** There is a bounded smooth domain $B$ with $W\Subset B$ such that its exterior and $B\setminus\overline K$ are connected. The common material lies within distance $\epsilon_n\to0$ of $\partial B$. The only $q\in H^1_0(B\setminus\overline K;\mathbb C)$ solving $(\Delta+k^2)q=0$ there and vanishing on $\partial W$ is zero.
* **An enclosing domain.** There is a bounded smooth domain $B$ with connected exterior and $W\Subset B$ such that $C_n\subset B$ for every $n$ and
  $$
                    \lambda_1^D(B\setminus\overline W)>k^2 .       \tag{2}
  $$
  One fixed open ball centered at a point of $\partial W$ stays free of $C_n$. In particular a fixed clearance suffices. Here $\lambda_1^D$ is the least Dirichlet eigenvalue.

**Theorem.** Suppose a nonzero linear combination of the measured incident plane waves has sign $\sigma$ under $S$, meaning $P(Sx)=\sigma P(x)$. If $E_\sigma=0$, full complex far-field agreement for all those waves in (1) is impossible for all sufficiently large $n$. Directions and coefficients may vary with $n$. More generally if there are $l$ independent incident combinations with this same sign giving agreement, then
$$
                                \dim_{\mathbb C} E_\sigma\ge l     \tag{3}
$$
is necessary along any infinite matching sequence.

In particular take any two directions exchanged by $S$. Their sum and difference give one combination of each sign. Thus both signs must occur in $E$. For $S=-I$ the conclusion applies uniformly to **every pair of opposite directions**. The hypotheses concern the limit and the common material. Neither $S K_n=K_n$ nor $S W_n=W_n$ is assumed.

## 2. Proof

Suppose there are matches along a subsequence. The total field $U_n$ for the smaller obstacle for any incident combination under consideration vanishes on both central boundaries. This follows from Rellich's lemma, the connected exterior of the larger obstacle and disjointness of the common material. It cannot vanish throughout the gap $G_n=W_n\setminus\overline K_n$ for a nonzero incident combination. Continuation would give zero throughout the smaller obstacle's exterior, whereas a nonzero plane-wave sum cannot decay at infinity. For the latter assertion average its squared modulus along a ray with distinct projected frequencies.

Normalize to $\|U_n\|_{L^2(G_n)}=1$. Then
$$
                \int_{G_n}|\nabla U_n|^2=k^2 .
$$
Extending the gap restrictions by zero gives a bounded sequence in $H^1$ on a fixed ball. Pass to a strong $L^2$ limit $u$ of norm one. It belongs to $E$ since it is supported in $\overline G$, solves the equation on compact subsets of $G$, and $G$ has smooth boundary. Convergence is smooth on compact subsets there.

Consider the part with the opposite sign
$$
                v_n(x)=\tfrac12(U_n(x)-\sigma U_n(Sx)).           \tag{4}
$$
Use the actual total fields in (4), continuing to use the same normalization. Choose a smooth $S$-invariant domain $H$ slightly larger than $K$ with $\overline H\subset W$, for instance by using a small parallel surface. It contains $\overline K_n$ and its reflection eventually. We can and do take $G\setminus\overline H$ connected. In the exterior of $H$ the two terms satisfy the Dirichlet condition on exactly the same common material. The incident terms cancel, so $v_n$ is outgoing there. On compact subsets of $W\setminus\overline H$ and in a collar of $\partial H$ it converges smoothly to
$$
                      v=(u-\sigma u\circ S)/2 .                  \tag{5}
$$
This is a Dirichlet eigenfunction on $G$ or zero.

We show that (5) must vanish. The main issue is that no bound on the incident coefficients after normalization is available. We use only the outgoing field (4).

Take a sphere of large radius $R$ centered at the origin enclosing $\overline B$ and the common material with a fixed free collar, and put $A=B_R\setminus\overline H$. Extend (4) by zero through $C_n$. Suppose first that its $L^2(A)$ norm is unbounded. After extraction divide (4) by that norm. In the bounded case leave (4) as it is. Denote the resulting fields by $q_n$. Their limit in the interior collar of the gap is $q_0=0$ in the first case and $q_0=v$ in the second. In either case the Cauchy data converge on $\partial H$.

The fields $q_n$ converge smoothly on a collar of the large sphere after extraction. Indeed on a slightly smaller fixed sphere the $L^2(A)$ bound and interior estimates give smooth convergence of Cauchy data. Use the outgoing Green representation there to obtain convergence on every exterior compact set and an outgoing limit. In particular the limit exists on both sides of $r=R$. Green's identity on $A$ with the material removed gives
$$
 \int_A (|\nabla q_n|^2-k^2|q_n|^2)\,dx
   =\int_{\partial B_R}\overline{q_n}\partial_r q_n\,dS
     -\int_{\partial H}\overline{q_n}\partial_{\nu_H}q_n\,dS .    \tag{6}
$$
Here $\nu_H$ points out of $H$. There is no material term and the zero extensions are in $H^1(A)$. This gives boundedness in $H^1(A)$ and hence a weak $H^1$ and strong $L^2$ limit $q$ on a subsequence.

The last integral in (6) has a real limit by Green's identity for $q_0$ on $H\setminus\overline K$ with zero trace on $\partial K$. The outgoing limit therefore has zero imaginary flux on $\partial B_R$. By the outgoing expansion this is $k$ times the squared far-field norm in the normalization with leading term $e^{ikr}r^{-(N-1)/2}q^\infty$. Rellich's lemma gives zero in the far exterior. Continuation gives zero on the whole exterior of $\overline B$, since every compact subset there is eventually free and the limits solve the equation. In particular $q$ has trace zero on $\partial B$.

Under the layer hypothesis the limit solves the equation throughout $B\setminus\overline H$. Glue on $q_0$ on $H\setminus\overline K$ using the collar convergence. This yields a solution in $H^1_0(B\setminus\overline K)$ with zero trace at $\partial W$, so the hypothesis gives zero.

Under the enclosing domain hypothesis take the real part of (6) and use lower semicontinuity. On $W\setminus\overline H$ the limit equals $q_0$. Its energy there is exactly the limit of the negative inner boundary term in (6), by its zero trace on $\partial W$. Subtracting this identity yields
$$
              \int_{B\setminus\overline W}
                      (|\nabla q|^2-k^2|q|^2)\,dx\le0 .
$$
The restriction has zero trace on both boundaries, so (2) gives $q=0$ there. In the fixed free ball across $\partial W$ the limit solves the equation. By continuation $q_0=0$ throughout $G$.

In both cases $q=0$ on $A$. This contradicts strong $L^2$ convergence with norm one in the unbounded case. The bounded case proves $v=0$ throughout $G$. Thus every normalized limit $u$ belongs to $E_\sigma$. For $l$ independent incident combinations first orthonormalize their total fields in the gap by complex linear combinations. Independence there follows from the continuation argument at the start. Each new incident combination retains its sign. The strong limits for a simultaneous subsequence are orthonormal members of $E_\sigma$. This proves (3).

## 3. A four-dimensional example

In the plane at $k=1$ take concentric disks of radii
$$
                  a=19.87766287\ldots,\qquad b=26.18353976\ldots .
$$
Precisely, define $Z_j(r)=J_j(a)Y_j(r)-Y_j(a)J_j(r)$. The [interval check](check_surrounding_symmetry.py) isolates the simultaneous root $Z_2(b)=Z_{20}(b)=0$ in the indicated boxes and excludes every other angular order. It uses the contraction $x\mapsto x-MF(x)$ for the two equations $F=0$, where $M$ inverts the Jacobian at the center. The displacement there is less than half the box radius and the infinity norm of the derivative throughout the box is less than $1/10$. Orders $j\ge b$ are excluded directly by the positive radial energy and angular potential $j^2/r^2$. The four eigenfunctions are thus $Z_j(r)\cos(j\theta)$ and $Z_j(r)\sin(j\theta)$ for $j=2,20$. This is a different crossing from the [orders 1 and 20](two-prescribed-annulus.md).

All four are even under inversion. With $S=-I$ the odd space is zero. Hence **opposite waves distinguish (1)** eventually for inversion-symmetric common material in any layer shrinking to a circle $r=c>b$ provided $Z_2(c)Z_{20}(c)\ne0$. Indeed a solution in the larger annulus vanishing on the intermediate circle has one of these expansions there, and continuation and the trace at $c$ force zero. The check includes $c=b^2/a=34.48985724\ldots$. No lower bound on passage widths is used. The difference of the opposite incidences suffices under these hypotheses.

Another choice is arbitrary inversion-symmetric common material inside radius $b+3$ with a fixed ball free at one point of $r=b$. For $B=B_{b+3}$ the first eigenvalue in (2) is at least $(\pi/3)^2-1/(4b^2)>1$ by writing each radial slice as $r^{-1/2}$ times a function with two zero endpoints and dropping the angular energy.

**What worked.** Reflection removes the incident part from (4) exactly. The vanishing flux in the limiting gap then forces that part to vanish outside the surrounding material. Compactness and the geometric tests exclude a field confined between the two regions. Neither the size of the incident coefficients after normalization nor a rate of convergence of the central boundaries enters.

**What remains.** At the crossing of orders 1 and 20 both signs occur under inversion. The count (3) alone permits an opposite pair there. A nonsymmetric array need not preserve the Dirichlet condition in (4), and a thick surrounding region can support modes omitted by (2).
