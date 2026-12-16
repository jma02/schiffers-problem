# Lower bounds on a hidden wall from two prescribed waves

Work in the plane at $k>0$ with bounded sound-soft obstacles of class $C^2$ and connected exterior. Choose any two distinct plane waves before measurement, including opposite directions. Let $F$ be the real column of the real and imaginary parts of the two total fields of $D$. Consider a regular simple closed analytic curve $\Gamma$ in the open exterior of $D$ on which $F=0$. Let $W$ be the closed region bounded by $\Gamma$. This is the condition forced on an entire new outer wall when two configurations
$$
                    K\cup A,\qquad W\cup A
$$
match both full complex far fields, $D=K\cup A$, $K\subset\operatorname{int}W$ and $A$ disjoint from $W$. Allow either $K$ or $A$ to be empty when the configurations are admissible. The condition follows from Rellich's lemma, and a smooth new wall in the fluid is analytic by the local zero arcs of a nonzero real solution.

Use outward normals of the individual solids. Write $q=\partial_\nu F$ on $\Gamma$. For an invertible real $4\times4$ matrix $T$ define
$$
           L_\Gamma(T)=\int_\Gamma
                   \left|\frac{d}{ds}\frac{Tq}{|Tq|}\right|\,ds .   \tag{1}
$$
Here $s$ is arclength. Cancel common real powers at isolated zeros, so a reversal of the representative of a line costs no length. This is the [variation of the normal derivatives](variation-along-all-common-zero-arcs.md) in the coordinates $T$. All matrices below can be formed from the four fields for the specified waves. No additional illumination is required.

**Theorem 1.** The following necessary conditions hold.

1. Set $M_0=\int_\Gamma qq^t\,ds$. Every such wall satisfies
$$
                       L_\Gamma(M_0^{-1/2})>2\pi .                 \tag{2}
$$
2. Suppose $W$ is strictly convex and $K$ is empty. For every unit vector $e$ the two matrices
$$
         \int_{\{\pm e\cdot\nu>0\}} |e\cdot\nu|qq^t\,ds            \tag{3}
$$
on $\Gamma$ are equal. Write $M_e$ for their common value. In the coordinates $T=M_e^{-1/2}$ **each of the two arcs** contributes more than $3\pi/2$ to (1), so $L_\Gamma(T)>3\pi$.
3. If $W$ is strictly convex and $K$ is present, write $p=\partial_{\nu_K}F$ on $\partial K$, assuming $K$ is a finite union of disjoint $C^2$ Jordan solids. Define
$$
  M_e=\int_\Gamma(e\cdot\nu)_+qq^t\,ds+
                 \int_{\partial K}(-e\cdot\nu_K)_+pp^t\,ds .
$$
Then $M_e=M_{-e}$, and
$$
       L_\Gamma(M_e^{-1/2})
          >3\pi-\frac{\pi}{2}
             \int_{\partial K}|e\cdot\nu_K|\,|M_e^{-1/2}p|^2\,ds .  \tag{4}
$$
No symmetry, relative size or convexity condition on the inner components is needed. The correction in (4) can be large. Estimate (2) always remains available in its own coordinates.

Here is the exterior comparison, which uses only the region **outside** the new wall in its area term. Let $\Sigma$ be any simple closed regular analytic curve in the exterior of $D$ enclosing $W$ in its interior, with $F|_\Sigma$ not identically zero. Let $J_\Sigma$ count the distinct common zeros on it. Use $L_\Sigma^{\rm val}(T)$ for (1) with the field $F|_\Sigma$ itself in place of the derivative. Let $E$ be the open fluid between the two curves, omitting $D$. Write $j_{0,1}$ for the first positive zero of $J_0$.

**Theorem 2.** For every invertible real $T$,
$$
    L_\Gamma(T)\ \le\ L_\Sigma^{\rm val}(T)+\pi J_\Sigma+
       2\pi\left\lfloor\frac{k^2 |E|}{\pi j_{0,1}^2}\right\rfloor. \tag{5}
$$
In particular when $k^2|E|<\pi j_{0,1}^2$ and $J_\Sigma=0$, the enclosing trace must have length strictly greater than $2\pi$ in the coordinates of (2), and greater than $3\pi$ in those of (3) when it applies. These are tests for a proposed wall. The matrices use normal data at that wall. The full patterns determine the fields throughout the common exterior by continuation, with no stability assertion.

## 1. Why the two arcs have to move

First, no nonzero real combination of the four functions vanishes on an open fluid set. Otherwise a complex combination of the two total fields has identically zero real part by continuation. The real part of the incident combination must decay at infinity. By taking mean squares along generic rays this part is identically zero, forcing zero coefficients except possibly for opposite directions. The outgoing combination then has zero real part and is zero by radiation and Rellich's lemma. The incident combination would have to vanish on $\partial D$, impossible for a nontrivial combination of two distinct plane waves, whose zeros are confined to parallel lines when present. This proves the independence also at opposite incidence.

Thus $q$ spans $\mathbb R^4$ on every open subarc, by Cauchy uniqueness. In particular all the indicated matrices are positive definite, and the line of $Tq$ varies on every subarc. At zeros, the first nonzero Taylor coefficient gives the extension as a line. The smooth unit representatives differing by signs have the same local length.

For any real solution $f$ in the gap $\Omega=\operatorname{int} W\setminus K$ with zero trace on its boundary,
$$
                 \int_{\partial\Omega}\nu_\Omega
                              (\partial_{\nu_\Omega} f)^2\,ds=0 .  \tag{6}
$$
Indeed for constant $e$ the vector
$$
       2(e\cdot\nabla f)\nabla f-e(|\nabla f|^2-k^2 f^2)
$$
has zero divergence and normal trace $(e\cdot\nu_\Omega)(\partial_{\nu_\Omega} f)^2$. Apply (6) to every real combination of $F$ and polarize. The normal of the gap is $-\nu_K$ on the inner components, giving $M_e=M_{-e}$. For strictly convex $W$ each set $e\cdot\nu>0$ or $<0$ on $\Gamma$ is one open arc.

We give the length estimate used for (2)–(4). Parametrize a curve of real lines by its length $s\in[0,L]$, writing $u(s)$ for a unit representative. Suppose a finite nonnegative measure $\mu$ on this interval satisfies
$$
                \int uu^t\,d\mu\ \le I .                          \tag{7}
$$
The inequality is in the sense of quadratic forms. Put
$$
         H(r)=
         \begin{cases}
          \cos^2 r,&0\le r\le\pi/2,\\
          0,&r>\pi/2 .
         \end{cases}
$$
Since the shorter angle between two lines is at most their intervening length, at every $s$,
$$
           \int H(|s-t|)\,d\mu(t)
              \le\int (u(s)\cdot u(t))^2\,d\mu(t)\le1.             \tag{8}
$$
Integrate in $s$ with Lebesgue measure on $[0,L]$ and atoms of mass $\pi/4$ at both endpoints. For each $t$ the resulting integral of the kernel is at least $\pi/2$, its integral over the whole real line. The left tail lost at the endpoint is at most $(\pi/4)H(t)$, since
$$
           \int_t^{\pi/2}\cos^2 r\,dr
                 \le\cos^2 t\int_0^{\pi/2}\cos^2 r\,dr
                        \quad(0\le t\le\pi/2).
$$
Use $\cos(t+y)\le\cos t\cos y$ in the remaining range. The right tail has the same estimate with $L-t$. The inequality is strict if $0<t<\pi/2$ at the left endpoint. Thus
$$
              L\ \ge\ \frac\pi2\big(\mu([0,L])-1\big),            \tag{9}
$$
strictly if $L>0$ and every open interval has positive mass.

In (3) push the measure $|e\cdot\nu||Tq|^2\,ds$ on each arc forward by length of the line of $Tq$, with $T=M_e^{-1/2}$. Its matrix in (7) is $I$, so it has mass four by the trace. The measure has full support since the derivative column is analytic and nonzero except at isolated points. This proves the two strict bounds in part 2. With inner material included, each arc still satisfies (7), since its matrix is $I$ less the positive semidefinite inner contribution for that sign. The sum of their masses is eight less the integral in (4). Adding the two strict versions of (9) proves (4).

For (2) use the measure $|M_0^{-1/2}q|^2\,ds$ on the whole closed curve, of mass four and matrix $I$. First (9) gives $L>3\pi/2$. In (8) we may therefore use circular distance on the length interval with endpoints identified. For every $t$ the integral in $s$ is then exactly $\pi/2$, with no endpoint atoms. There is strict slack because on the open pieces at circular distance greater than $\pi/2$ the kernel is zero while $u(s)\cdot u(t)$ cannot vanish on any open piece for fixed $s$, by the spanning property. This gives $L>2\pi$.

## 2. Transferring changes of sign with a finite area cost

Take a real coefficient row $c$ and set $f=c\cdot TF$. Assume $f|_\Sigma$ is not identically zero. Suppose $\partial_\nu f$ on $\Gamma$ has $b$ cyclically ordered values of alternating strict sign, $b$ even. Just outside the wall there are short normal segments of these same signs. Assign each marked point to the connected sign domain in $E$ reached by its segment.

Call a domain confined if it reaches no point on $\Sigma$ at which $f\ne0$. In this definition reaching a point means having it in the closure. Strict sign there and the smooth local boundary then give a path ending at that point. A confined domain has zero boundary values everywhere, including along the material. Restriction of $f$ to it belongs to $H^1_0$ by truncation away from zero and has Rayleigh quotient $k^2$. Thus by Faber–Krahn the number of confined domains is at most
$$
                       P=\left\lfloor\frac{k^2|E|}
                                            {\pi j_{0,1}^2}\right\rfloor .
$$

As long as the list uses a confined domain, some confined domain has just one mark on the current list. To prove this, suppose a confined domain occurs at least twice. Join two of its marks by a simple arc with interior in that domain, starting and ending along the short segments. In the geometric annulus between $\Gamma$ and $\Sigma$ this cuts off a disk on the side away from $\Sigma$. Both intervals of the cyclic list between the chosen marks have an opposite sign, so the disk side contains a mark from another domain. That other domain is confined and all its marks are strictly inside the cut-off interval, since its paths cannot cross the arc. If it has more than one mark repeat within the disk, with strictly fewer intervening marks. This yields the assertion by finite descent. Holes in the fluid can only restrict the available paths.

Delete that single mark and one neighbor, retaining alternation, allowing the list to become empty. This removes one confined domain from the list permanently. After at most $P$ such deletions all remaining marks reach $\Sigma$. No domain then occurs twice, by the same separation argument. Join them to $\Sigma$ by paths in their distinct domains. Disjoint paths across the geometric annulus preserve cyclic order up to reversal, by cutting along one of them. Thus
$$
               b\le \#\{f|_\Sigma=0\}+2P .                         \tag{10}
$$

Partition $\Gamma$ cyclically at points with $q\ne0$. For rows with no zero projection at these finitely many points, the number of sign transitions gives such a $b$ by retaining one point from each run. Integrate (10) over the unit sphere of rows with normalized surface measure. The integral of one transition indicator is the angle between the unit vectors at the two ends divided by $\pi$, by the two sectors formula. Refine partitions on closed pieces avoiding common zeros. Their total length after omitting arbitrarily short neighborhoods of the zeros tends to (1). The omitted connecting edges contribute nonnegatively. On the right the integral of the zero count equals $J_\Sigma+L_\Sigma^{\rm val}(T)/\pi$ by [the analytic trace argument](variation-along-all-common-zero-arcs.md#1-an-inequality-from-the-field-on-an-enclosing-circle). This proves (5). The integration is an identity used to obtain a deterministic bound for every prescribed pair. $\square$

## 3. A test for the relative strengths of the two waves

There is also a consequence of (6) requiring no change of coordinates. Suppose $W$ is strictly convex and $K$ is empty. Let $g_j=\partial_\nu U_j$ on $\Gamma$ for the two complex total fields. Define
$$
             \lambda=\frac{\int_\Gamma |g_2|^2\,ds}
                            {\int_\Gamma |g_1|^2\,ds}.
$$
Then either $|g_2|^2=\lambda |g_1|^2$ identically, or
$$
                       |g_2|^2-\lambda |g_1|^2                    \tag{11}
$$
has at least **four cyclic changes of sign**. Indeed (11) is orthogonal to $1,\nu_1,\nu_2$ by definition and (6). It has both signs if nonzero. If it changed sign just twice, take the affine function of $\nu$ whose zero line joins the two corresponding points of the unit circle. Strict convexity makes the normal traverse that circle once injectively. With a choice of sign the affine function times (11) is nonnegative and positive on a subarc, a contradiction. The same proof applies to any two nontrivial real combinations in place of the complex fields.

**What worked.** The translation identity gives two equal matrices, one on each side of the wall as selected by the normal. A direct integral of the squared cosine forces length on each side. The exterior comparison counts lost alternations by confining domains entirely outside the new wall.

**What did not suffice.** The coordinates in (2) and (3) can differ greatly from the original relative amplitudes of the measurements. A small length in the original coordinates alone gives no contradiction. With inner components one cannot discard their contribution in (4) or infer (11) from the outer data alone. The [checks](check_hidden_wall_bounds.py) verify the multiplier identity, the kernel estimates and the matrix correction.
