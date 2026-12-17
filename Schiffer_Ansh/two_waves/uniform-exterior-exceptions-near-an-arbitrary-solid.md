# Uniform exterior exceptions near an arbitrary solid

Fix a reference sound-soft solid $K\subset B_{R_0}$ in $\mathbb R^n$, $n\ge2$, and a frequency $k>0$ in wavenumber units. All solids are bounded, closed, have $C^2$ boundary and connected exterior, and can be disconnected. Write $K_i$ for the finitely many connected components of $K$. Fix $R>R_0$. For $D\subset B_{R_0}$ use the one harmonic function
$$
  \Delta h_D=0\ \text{in }B_R\setminus D,\qquad
                     h_D|_D=0,\qquad h_D|_{\partial B_R}=1 .
$$
Let $\lambda_j$ denote Dirichlet eigenvalues of $-\Delta$ in the interior, counting multiplicities, and let $v_k$ be the volume of the ball whose first such eigenvalue equals $k^2$. Choose $0\le m<v_k$. Use the following neighborhood of $K,k$ for a solid $D$ and wavenumber $\kappa$,
$$
 \begin{split}
  &D\subset B_{R_0},\quad
       \|h_D-h_K\|_{L^2(B_R)}+|\kappa-k|<\varepsilon,\\
  & |K_i\setminus D|\le m\quad
              \text{for every }i\text{ with }\lambda_1(K_i)\le k^2 .
 \end{split}                                                       \tag{1}
$$
In particular one can require small volume loss on each component. On a component with $\lambda_1(K_i)>k^2$ no volume check is needed. There is no symmetry condition.

**Theorem 1.** There are compact sets $\Sigma\subset S^{n-1}$ and $\mathcal P\subset\Sigma\times\Sigma$, defined using only $K,k$, with the following properties.

* A single integer bounds the number of members of $\Sigma$ on **every** great circle. For each $d$ the set of $e$ with $(d,e)\in\mathcal P$ is finite, with a bound independent of $d$. In particular in the plane both exceptional sets are finite.
* For any compact set of directions disjoint from $\Sigma$, take $\varepsilon$ sufficiently small in (1). A competitor $E$ matching the full complex far field of $D$ at $\kappa$ for any one of those directions must satisfy $E\subset D$.
* For any compact set of ordered pairs disjoint from $\mathcal P$, take $\varepsilon$ sufficiently small in (1). A competitor matching both patterns for any **distinct** directions in this set must satisfy $E\subset D$. The compact set may include diagonal points as limits of distinct pairs.

There is no bound on the geometry or position of $E$ in the hypotheses.

**Theorem 2.** For two distinct prescribed directions the conclusion $E\subset D$ of Theorem 1 improves to $E=D$, with a possibly smaller tolerance, if
$$
 \begin{cases}
       \lambda_5(K_i)>k^2\quad\text{for all }i,& n=2,\\
       \lambda_5(K)>k^2,& n\ge3 .
 \end{cases}                                                       \tag{2}
$$
The second condition may also be taken componentwise if distinct components of $K$ have fixed disjoint open neighborhoods and no connected component of $D$ meets two of those neighborhoods. No separation between the incident directions is required. They may be opposite.

Thus, under (2), for **any prescribed first direction** and any open arc of a great circle there are choices of the second direction in the arc, excluding only a finite set and the first direction, which work throughout a neighborhood (1). The choices use a reference solid, with no measurements of the unknown solid. In the plane, one can also choose the second direction anywhere on the circle outside the finite exceptional row. The argument does not supply a numerical tolerance.

**Example.** In the plane take any finite number of disjoint closed disks of radius $5/k$ with positive gaps. The fifth level on each is $(j_{2,1}/5)^2 k^2>k^2$, whereas two such disks already give a combined fifth level below $k^2$ by the usual separated disk spectrum. One can therefore fix **any** pair of distinct directions, including opposites, and rotate the reference configuration through an arbitrarily small angle to obtain a neighborhood (1) identified by that exact pair. Indeed the inverse rotation moves the first direction on the circle, so one can avoid the finite $\Sigma$ before applying Theorem 2 and rotating back. The same rotation conclusion holds for every planar reference satisfying (2). There is no bound on the diameter or total area across these examples. This statement does not promise that zero rotation works for a specified reference.

## 1. Compactness, including loss of material inside the reference

Take (1) along a sequence with $\varepsilon\downarrow0$. Set $h_j=h_{D_j}$. By comparison with a fixed cutoff its Dirichlet energy is bounded, so $h_j\rightharpoonup h_K$ in $H^1$. In fact the convergence is strong. The energies equal the outer flux integrals on $\partial B_R$ by Green's formula. Those integrals equal the flux on a fixed intermediate sphere in $R_0<|x|<R$ by harmonicity. They converge by interior estimates on that annulus. Also $|D_j\setminus K|\to0$, since $h_K>0$ in $B_R\setminus K$ and $h_j=0$ on $D_j$.

We first note an interior exclusion. If $Z_j$ vanish almost everywhere on $D_j$ and converge almost everywhere to $Z$, then
$$
             |\{Z\ne0\}\cap K_i|\le m
                         \quad\text{if }\lambda_1(K_i)\le k^2     \tag{3}
$$
by Fatou's lemma. If $Z\in H^1_0(\operatorname{int}K)$ is nonzero, this implies
$$
                      \int|\nabla Z|^2> k^2\int|Z|^2 .             \tag{4}
$$
Indeed high first eigenvalues already give the strict bound on their components. On the others use the support-volume form of Faber–Krahn, obtained by rearranging $|Z|$ on that component, and $m<v_k$. This step concerns functions zero on $D_j$, not all functions on $K$.

Let $U_j$ be total fields extended by zero into $D_j$, allowing converging scalar multiples of incident plane waves with directions tending to $d$. Given local weak $H^1$, strong $L^2$ and almost everywhere convergence, their limit $U$ has **zero trace on the reference wall from both sides**. In fact testing the harmonic equation by $|f|^2/(h_j+\rho)$ gives
$$
           \int |f|^2|\nabla h_j|^2/(h_j+\rho)^2
                                \le4\int|\nabla f|^2,\qquad \rho>0 \tag{5}
$$
for $f$ supported in $B_R$ and vanishing on $D_j$, first by truncation if necessary. Take $f=\chi U_j$ with $\chi$ one near $K$ and compactly supported in $B_R$. Pass to the limit using Fatou on a subsequence with almost everywhere gradient convergence of $h_j$, then let $\rho\downarrow0$. In an exterior collar $h_K$ is comparable to distance from the wall and its gradient is bounded below by a positive constant by the boundary point lemma and compactness. Thus $|U|^2$ divided by squared distance is integrable there. The trace is zero by restriction to almost every normal line, and it agrees from both sides since $U$ is locally $H^1$.

On the reference exterior $X=\mathbb R^n\setminus K$, the limit is the ordinary field for $K$ and the limiting incident part. In $B_R\setminus K$ subtract the harmonic equation tested by $U_j\varphi$ from the field equation tested by $h_j\varphi$. Passing to the limit gives
$$
          \int\big((h_K\nabla U-U\nabla h_K)\cdot\nabla\varphi
                                  - k^2 h_K U\varphi\big)=0.
$$
Taking $\varphi=f/h_K$ on compact subsets there gives the free equation since $h_K$ is harmonic. The outer region is free, and representation on a fixed sphere preserves the outgoing condition for the scattered part. The trace just proved gives the assertion by exterior uniqueness.

Inside $K$ the limit vanishes. To see this take a real smooth cutoff $\chi$ equal to one near $K$ with compact support. We have
$$
       \int|\nabla(\chi U_j)|^2
                 =\int(\kappa_j^2\chi^2+|\nabla\chi|^2)|U_j|^2 .
$$
The left side is lower semicontinuous and the right side converges. The limit field satisfies the equality on $X$ by its zero trace and free equation. Subtracting leaves $\int_K|\nabla U|^2\le k^2\int_K|U|^2$, so (3)–(4) force vanishing.

For incident amplitudes bounded and converging, these local bounds always hold after extraction. Otherwise divide by a diverging $H^1(B_{R+1})$ norm, use interior estimates about $\partial B_R$ and exterior representation for bounds on larger balls, and take the limits just considered with zero incident part. They give $U=0$ throughout space. The cutoff identity with $\chi=1$ on $B_{R+1}$ contradicts normalization. For unit plane waves the far scattered fields in physical space are bounded by $C|x|^{-(n-1)/2}$ at large distances along the sequence by exterior representation.

## 2. Fixed tests for both limiting directions

Write $u_d$ for the physical reference total field in $X$ extended by zero on $K$. Choose $L$ using only $K,k$ so $K\Subset B_L$ and all $u_d$ are nonzero outside $B_L$, by uniform decay of the scattered fields. Let $\Sigma$ consist of the directions admitting an indicator $Q$ supported in $\overline B_L\setminus\operatorname{int}K$, with
$$
                 \int Q\ge v_k,\qquad Q u_d\in H^1(\mathbb R^n).   \tag{6}
$$
The set $\mathcal P$ consists of pairs admitting the **same** such indicator for both fields. On the diagonal $(d,d)$ require in addition $Q\partial_a u_d\in H^1$ for some unit tangent $a\perp d$, where the derivative is in incidence direction along the sphere. All indicators are taken up to null sets.

Suppose a sequence as in Section 1 has competitors $E_j$ protruding outside $D_j$. All are contained in one ball, possibly larger than $B_L$. Indeed at any farthest competitor point outside $B_R$ the true total field must vanish by equality from the unbounded common exterior and continuity along the outward ray, impossible at radii tending to infinity. Let $G_j$ be that common exterior. Take a connected component $\Omega_j$ of
$$
                (\mathbb R^n\setminus D_j)\setminus\overline G_j
$$
containing an interior point of $E_j$ outside $D_j$. It carries the true fields with zero boundary values by the Dirichlet conditions and equality from $G_j$. Their restrictions are in $H^1_0(\Omega_j)$ by truncating the real and imaginary parts away from zero, and nontriviality follows from exterior continuation.

The restrictions of the first fields extended by zero have bounded $H^1$ norms and support in one ball. Their $L^2$ norms cannot tend to zero along a subsequence. Suppose they did. Since $U_j\to u_d$ almost everywhere in $X$ and $u_d$ is nonzero almost everywhere there, after extraction the indicators of $\Omega_j$ tend to zero almost everywhere in $X$. Now divide the restrictions by their own $L^2$ norms. The new functions have norm one, squared gradient norm $\kappa_j^2$, and a further subsequence converges strongly in $L^2$ and almost everywhere. The limit is supported on $K$, lies in $H^1_0(\operatorname{int} K)$ by boundary regularity, and satisfies (3). Lower semicontinuity contradicts (4).

It follows that the unnormalized restricted fields have a nonzero $L^2$ limit after extraction. In $X$ almost everywhere convergence of the fields and restrictions gives almost everywhere convergence of $\mathbf1_{\Omega_j}$ to an indicator $Q$, using $u_d\ne0$ almost everywhere. Set $Q=0$ on $K$. Since $U=0$ on $K$ the limiting restriction is $Qu_d$ everywhere up to null sets. It has squared gradient norm at most $k^2\|Qu_d\|_2^2$ by lower semicontinuity. The support-volume inequality gives $\int Q\ge v_k$. Outside $B_L$ the indicator is locally $H^1$ by division by the nonzero $u_d$, hence constant there and zero by bounded support. This proves (6).

For a second matched wave repeat the restriction with **the same** $\Omega_j$. When both directions approach $d$, divide their field difference by the Euclidean distance of the directions. Extract a limiting unit tangent $a$ from the normalized direction differences. The incident differences divided by the same distance converge smoothly on compact sets to $ik(x\cdot a)e^{ikx\cdot d}$. Section 1 applies unchanged, since it used only compact smooth convergence of the incidents and exterior representation. Thus both restrictions, including this normalized one, have $H^1$ limits in the weak sense with the same multiplier $Q$. This proves the necessary condition defining $\mathcal P$.

Both sets are compact. For instance given convergent directions with indicators as in (6), the products have uniformly bounded $H^1$ norms by Sobolev locality, since
$\nabla(Qu_d)=Q\nabla u_d$ almost everywhere and reference fields depend smoothly on direction in local $H^1$. Strong $L^2$ and almost everywhere subsequential convergence recover an indicator as before, with volume preserved by bounded support. When taking limits on the diagonal one uses the divided differences of products if the directions are distinct, or passes to a convergent subsequence of unit tangents if already equal. This proves compactness and, by the preceding necessary conditions, the stability statements in Theorem 1.

**Finite rows.** Let $N$ be the Dirichlet eigenvalue count of $B_L$ through $k^2$. At most $N(2^N-1)$ different second directions occur in each row of $\mathcal P$. Here is the [indicator counting argument](axial-incidence-and-all-relative-orientations.md#1-a-bound-in-the-limiting-equation) in this setting. Fix $d$. Indicators supported in $\overline B_L\setminus\operatorname{int}K$ with $Qu_d\in H^1$, temporarily omitting the volume requirement, are closed under intersections. Indeed $(z,w)\mapsto z\min(1,|w|/|z|)$, zero for $z=0$, is Lipschitz by projection onto the disk of radius $|w|$. On two products with $u_d$ it gives the product for the intersection. Differences of nested sets and unions follow by linearity.

Each nonzero piece of the partition of the union made by finitely many indicators thus gives a nonzero $Qu_d$. Testing the exterior equation against its conjugate gives gradient energy $k^2\|Qu_d\|_2^2$ by locality. The test is admissible by zero trace on $K$. Disjointness gives the same Rayleigh quotient on their span. Thus there are at most $N$ pieces by the min–max principle, and at most $2^N-1$ nonzero indicators. For fixed $Q$ the same energy identity applies to any combination of the allowed products $Qu_e$. These are independent for distinct $e$, since a relation would vanish on a positive-volume set in $X$, hence everywhere there by analyticity. Distinct plane waves cannot have a nonzero combination decaying at infinity, by averaging the squared modulus along a ray with distinct projected frequencies. This gives at most $N$ choices for each $Q$, as claimed.

## 3. One finite bound for all great circles

We use the [angular trace result, Sections 1 and 7](../scratchpad/soft-angular-exceptional-rivals.md#7-any-dimension-on-any-prescribed-great-circle) in the physical exterior. For a great circle $C$ write
$$
                    S_C=\{x\in X:\ u_d(x)=0\text{ for all }d\in C\}.
$$
On any compact subset of $X\setminus S_C$ only finitely many $d\in C$ have a spatial zero set of dimension $n-1$ there. This is the local angular theorem, independent of whether a competitor exists. Also $X\setminus S_C$ is connected. Indeed $S_C$ is bounded, relatively closed and of volume zero. A bounded complementary component would carry all the $u_d$ for $d\in C$ as independent Dirichlet eigenfunctions by zero-trace truncation and continuation, contradicting finite multiplicity.

Choose a connected bounded open set $T$ which is a finite union of balls, with $\overline T\subset X\setminus S_C$, meeting the exterior of $\overline B_L$, and such that
$$
                         |(X\cap B_L)\setminus T|<v_k .
$$
Cover a compact set of sufficient volume by finitely many interior balls, then add finite ball chains along paths to a common exterior point. For any $d\in\Sigma$, (6) shows that $Q$ is one on a positive-volume part of $T$ and zero on another. It is locally constant up to null sets off the zeros of $u_d$. Hence those zeros separate $T$ and have dimension $n-1$ there. In fact a real analytic set of dimension at most $n-2$ cannot disconnect a connected open set, by perturbing paths transverse to a locally finite smooth stratification.

The same $\overline T$ avoids $S_{C'}$ for all great circles $C'$ near $C$ by compactness and continuity. Define
$$
                B_T=\{d:\ \dim\{x\in T:u_d(x)=0\}=n-1\}.
$$
We have $\Sigma\subset B_T$, and $B_T\cap C'$ is finite on this neighborhood by the angular result. A finite cover of the Grassmannian by these neighborhoods gives finitely many sets $T$. Their corresponding $B_T$ have intersection $B$ containing $\Sigma$ and meeting **every** great circle in a finite set.

To obtain one bound, $B$ is definable in the real field with restricted analytic functions. Indeed the reference field is jointly real analytic in position and direction on the physical exterior, by the fixed exterior solution operator and interior analyticity, or the layer formula of the angular proof. On each of the compact sets just used finitely many analytic coordinate boxes suffice. The balls and sphere are semialgebraic, and fiber dimension is definable. Now the family of intersections of $B$ with two-dimensional linear planes through zero is definable, parametrizing planes for example by orthogonal projection matrices of rank two. Uniform finiteness for such families gives one bound on their cardinalities. See [Coste, *An Introduction to O-minimal Geometry*, Theorems 3.12 and 3.18](https://www.researchgate.net/publication/228392940_An_introduction_to_O-minimal_geometry) for the component bound and fiber dimension. This proves the remaining assertion of Theorem 1.

## 4. Competitors contained in the true solid

Suppose instead $E_j\subsetneq D_j$. Let $C_j$ be any connected component of $\operatorname{int}D_j\setminus E_j$. The two total fields for $E_j$ have zero trace there by equality in the exterior of $D_j$ and their own boundary condition. As before their restrictions belong to $H^1_0(C_j)$. Their real and imaginary parts are four independent real eigenfunctions, even for opposite incidences. For clarity, a real relation would give a complex linear combination of the two fields with zero real part throughout the connected exterior of $E_j$. Its incident part would then have real part decaying at infinity, hence identically zero. The outgoing remainder would be purely imaginary and therefore also incoming, so zero. The incident combination itself would have to vanish on the boundary of $C_j$. For nonopposite directions its identically zero real part already gives zero coefficients by independence of the four signed frequencies. For opposite directions the combination is constant on lines perpendicular to the incidence axis, and every such line through a point of $C_j$ reaches its boundary. Thus it vanishes throughout $C_j$ and again both coefficients are zero.

Since $C_j$ is connected its first eigenvalue is simple, strictly below this multiple eigenvalue. Hence **five** orthonormal real functions on $C_j$ span a space with every Rayleigh quotient at most $\kappa_j^2$. Extend these functions by zero. After extraction they converge weakly in $H^1_0(B_R)$ and strongly in $L^2$, preserving orthonormality. Since $|D_j\setminus K|\to0$, their limits vanish outside $K$ and belong to $H^1_0(\operatorname{int}K)$. Every quotient on the limiting span is at most $k^2$ by weak lower semicontinuity for each linear combination. Thus $\lambda_5(K)\le k^2$.

If no component of $D_j$ can meet two of the fixed disjoint neighborhoods in Theorem 2, pass to a subsequence so $C_j$ can approach just one $K_i$. More precisely it must meet some neighborhood for large $j$, since otherwise all five limits are zero. On a subsequence the index is fixed, and the limits are supported on this $K_i$. This gives $\lambda_5(K_i)\le k^2$.

In two dimensions this separation at the scale of the reference components follows from (1). Around each $K_i$ take a small fixed exterior collar with disjoint closure from the other reference solids. Use two fixed distances $0<t_1<t_2$ within the collar and disjoint outer neighborhoods for different $i$. By strong $H^1$ convergence of $h_j$ and slicing in normal coordinates, for all large $j$ some parallel curve with distance between $t_1$ and $t_2$ has $h_j-h_K$ small in $H^1$ on the curve, hence uniformly small by the one-dimensional Sobolev inequality. The constants are uniform in this fixed collar. The function $h_K$ has positive minimum on the closed band. Thus $D_j$ misses this entire curve, which separates the inner neighborhood of $K_i$ from the others. Equivalently one can slice the whole level set of the exterior distance in the collar at once. Applying this to all $i$ proves the componentwise assertion and Theorem 2.

**What worked.** The reference exterior is used only where its ordinary total field is defined. In (6) the limiting indicator can be detected even without convergence of the competing boundaries. For a hidden competitor the five-dimensional space is taken before passing to a limit. No lower bound on the angle between the waves, or on the sizes of four unnormalized restrictions, is needed.

**What remains.** The first theorem for arbitrary reference solids excludes protrusions away from a compact exceptional set. It does not rule out a buried competitor when (2) fails. Even with (2) an individual pair in $\mathcal P$ is unresolved by this test. The [checks](check_reference_components.py) illustrate the spectral distinction between separate and combined components and verify the indicator count, volume scaling and direction difference formula. They do not compute the exceptional directions.
