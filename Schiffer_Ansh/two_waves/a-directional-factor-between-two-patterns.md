# A directional factor between the two measured patterns

Use two distinct prescribed directions $a,b$ for the sound-soft problem in $\mathbb R^n$, $n\ge2$, at any fixed positive wavenumber. Obstacles are nonempty bounded open sets with $C^2$ boundary and connected exterior. We allow several components, and impose no common enclosure, nesting or symmetry. Write $F_a,F_b$ for the two complex far fields of one obstacle. For $u=(u_a,u_b)\in\mathbb C^2$ set $F_u=u_a F_a+u_b F_b$.

**Theorem 1.** For opposite directions $b=-a$, suppose there are $q\in\mathbb C^n\setminus\{0\}$ and $u,v\in\mathbb C^2$, $u\ne0$, such that
$$
                 i(q\cdot\theta)F_u(\theta)+F_v(\theta)=0          \tag{1}
$$
on an open set of observation directions. Then the two patterns determine the obstacle uniquely.

The dot product is bilinear. Any affine constant can be absorbed into $v$. In particular the result applies if one pattern is an affine function of the observation direction times the other. In the plane, writing $z=\theta_1+i\theta_2$, the factor $q\cdot\theta$ can involve both $z$ and $z^{-1}$. Clearing $z^{-1}$ can give a quadratic ratio beyond the [fractional linear test](fractional-linear-ratios-of-two-patterns.md).

**Theorem 2.** For any two distinct directions suppose (1) holds and two different obstacles give the patterns. Then both numbers
$$
                 p_j=v_j+i(q\cdot j)u_j,\qquad j=a,b              \tag{2}
$$
are nonzero. If there is a real unit vector perpendicular to $q$, then $|p_a|=|p_b|$. Such a vector always exists in $n\ge3$.

For a real $q$, put $c=(a+b)/2$, $\ell=q\cdot(a-b)/2$. Even for a single obstacle, (1) requires $\ell\ne0$ and
$$
     \int_{S^{n-1}} \big((q\cdot(\theta-c))^2-\ell^2\big)
                         |F_u(\theta)|^2\,dS(\theta)=0 .            \tag{3}
$$
If $q$ is a complex multiple of a real vector, divide (1) by that multiple first. Tests (1)–(3) use the two measured patterns only.

## 1. A real positive definite matrix inside any region of disagreement

Scale to $k=1$. The common multiplicative factor in the scaled far fields does not matter. Analyticity extends (1) to the whole sphere. Let $U,V$ denote the total fields for incident coefficients $u,v$ at one obstacle. Differentiating the outgoing correction multiplies its far field by $i q\cdot\theta$. Thus Rellich's lemma and continuation give
$$
           q\cdot\nabla U+V=P,\qquad
           P(X)=p_a e^{ia\cdot X}+p_b e^{ib\cdot X}               \tag{4}
$$
throughout the exterior. In particular the outward normal $\nu$ of the material and $h=\partial_\nu U$ satisfy
$$
                              (q\cdot\nu)h=P                      \tag{5}
$$
on its whole wall. The function $P$ is not identically zero. Otherwise $h$ vanishes on an open patch where $q\cdot\nu\ne0$, so $U=0$ by Cauchy uniqueness. That contradicts the nonzero incident sum and decay of its correction. Every real unit vector occurs as a normal by maximizing its linear function on the closed bounded material. If $q$ has a perpendicular real unit vector, (5) forces $P$ to vanish somewhere, hence $|p_a|=|p_b|$.

Suppose a different obstacle gives the same patterns. Write $G$ for the unbounded common exterior. Choose either physical exterior $E$ so that $E\setminus\overline G$ has a nonempty connected component $C$, using the fields of that obstacle in (4). Such a side exists by the open difference of the solids. The restrictions of $U,V$ to $C$ are Dirichlet eigenfunctions at one, allowing the zero function for $V$. They vanish on native walls by the boundary condition and on the other walls facing $G$ by equality on $G$. Truncation at small absolute heights gives membership in $H^1_0(C)$ as in [the two-wave independence proof](two-prescribed-eigenspaces.md). No regularity of the boundary of $C$ is required. For any two such eigenfunctions $f,g$,
$$
                          \int_C\bar f\,\partial_j g=0 .             \tag{6}
$$
Indeed use $X_j g,X_j\bar f$ in the two weak equations and subtract, then integrate by parts using the zero extensions.

Form the matrix
$$
                    M_{hl}=\int_C\partial_h\bar U\,\partial_l U .
$$
It is **real symmetric positive definite**. It is Hermitian, and integration by parts twice gives symmetry without conjugation, first for compactly supported approximants and then in the limit. Vanishing of the quadratic form in a nonzero real direction would make the zero extension of $U$ constant along almost every parallel line, hence zero by compact support. This contradicts continuation from $C$.

For every real vector $\xi$ perpendicular to each direction occurring with nonzero coefficient in $P$, (4) and (6) yield
$$
 \xi^t Mq=\int_C (\partial_\xi\bar U)(P-V)
          =-\int_C\bar U\,\partial_\xi P=0 .                       \tag{7}
$$
If only one direction occurred, $Mq$ would be a complex multiple of that direction. The invertible real matrix $M$ would make $q$ a complex multiple of a real vector. Then (5) would give a zero of a single plane wave. This proves the nonvanishing assertion.

If $b=-a$, (7) still makes $q$ a complex multiple of a real vector. Divide (4) to make $q$ real. By (5) the two incident coefficients in $P$ have equal modulus, so a further common phase on $U,V,P$ makes $P$ real everywhere. The imaginary part of (4) gives
$$
                   q\cdot\nabla\Im U+\Im V=0 \quad\text{in }C .
$$
Its terms are orthogonal by (6), hence both vanish. The same line argument as for $M$ gives $\Im U=0$ on $C$. This contradicts [real independence including opposition](two-prescribed-eigenspaces.md). Explicitly, continuation would make $U$ real throughout $E$. The imaginary part of its incident combination would then decay, hence be zero by periodicity along $a$. Its outgoing correction would be real and therefore incoming as well, so zero. The remaining incident field has only parallel hyperplanes of zeros and cannot vanish on a closed bounded smooth wall. This proves Theorem 1.

## 2. A flux test on a single obstacle

Now take $q$ real. By (5) we can choose the common phase so that
$P=e^{ic\cdot X}S(X)$ with $S$ real and $c\cdot\nabla S=0$. This uses the two equal moduli and $c\cdot(a-b)=0$. Consider
$$
                 W=(q\cdot\nabla-i q\cdot c)U .
$$
On the native boundary $\Gamma$ its trace is $P$ and
$$
           \partial_\nu W=\operatorname{div}_\Gamma(h q_T)
                             -i(q\cdot c)h,\qquad
                        q_T=q-(q\cdot\nu)\nu .                    \tag{8}
$$
For a weak justification apply the divergence theorem to
$B_i=\sum_j\partial_j(q_j\partial_i U-q_i\partial_j U)$.
The vector $B$ has divergence zero and equals $\nabla(q\cdot\nabla U)-q\Delta U$. The last term has zero trace by the equation. Pair the normal component with a smooth test extended into a collar, integrate the two derivatives by parts, and use antisymmetry to remove the Hessian of the test. The remaining boundary term is the tangential gradient of the test dotted with $-h q_T$, proving (8). These integrations hold for local $H^2$ regularity up to the $C^2$ wall, with the normal derivatives of $W$ understood weakly.

By (8),
$$
  \Im\int_\Gamma\bar W\,\partial_\nu W
    =\Im\int_\Gamma -h q_T\cdot\nabla_\Gamma\bar P
                                     -i(q\cdot c)h\bar P
    =-\int_\Gamma(c\cdot\nu)|P|^2=0 .                              \tag{9}
$$
In fact where $q\cdot\nu\ne0$ substitute $h=P/(q\cdot\nu)$ and use $\Im(P\nabla\bar P)=-c|P|^2$. On the remaining set $P=0$ and its tangential gradient vanishes almost everywhere there, as for any smooth function on its zero set. The last equality follows by integration over the solid because $c\cdot\nabla |P|^2=0$.

For completeness compare (9) to the flux of $U$ on a large sphere. Use the convention $w(X)\sim e^{ir}r^{-(n-1)/2}F_u(\theta)$ for its outgoing correction. Write
$$
     I(e,w)=\int_{\partial B_R}(\bar e\,\partial_r w
                                      -w\,\partial_r\bar e)\,dS .
$$
For $e_j=e^{ij\cdot X}$, translating the integration sphere slightly does not change $I(e_j,w)$ by Green's identity outside the material. Equivalently translate both functions on the fixed sphere. Differentiating with respect to this translation gives
$$
                I(e_j,q\cdot\nabla w)=i(q\cdot j) I(e_j,w).
$$
In the imaginary flux $\Im\int\bar U\,\partial_r U$ the pure incident term vanishes and the mixed term is $\Im I(u_a e_a+u_b e_b,w)$. Passing from $U$ to $W$ multiplies this mixed term by $\ell^2$, since the incident and outgoing factors in each pairing give conjugate multipliers with $q\cdot(j-c)=\pm\ell$. The pure outgoing fluxes in the limit are respectively
$$
                   \int |F_u|^2,\qquad
                   \int (q\cdot(\theta-c))^2|F_u|^2.
$$
The two total fluxes are zero by the Dirichlet condition for $U$ and by (9) for $W$. Subtracting $\ell^2$ times the first identity from the second gives (3). If $\ell=0$ this forces $F_u=0$ by continuity. That is impossible since a nonzero combination of two distinct plane waves cannot vanish on the boundary of a bounded smooth obstacle. This proves Theorem 2. $\square$

**What worked.** The reality of the gradient matrix makes a complex directional factor equivalent to a real one at opposition. The boundary equation then supplies a real standing wave, whereas the two measured total fields have four independent real parts. For other angles the shifted directional derivative has zero total flux despite its nonzero wall values.

**Limits.** Condition (1) uses a single common differentiated field. A sum of derivatives of two independent combinations with two unrelated coefficient vectors need not have this form. No general match is known here to imply (1). The [checks](check_directional_factor.py) test the gradient matrices and the flux calculation separately, including outgoing data with nonzero flux.
