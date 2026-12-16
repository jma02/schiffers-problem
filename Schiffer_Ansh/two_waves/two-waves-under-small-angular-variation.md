# Two prescribed waves under small angular variation

Let $n\ge3$. Use bounded closed sound-soft solids with $C^2$ boundary and connected exterior. Scale lengths by the given wavenumber, so that $(\Delta+1)U=0$ in the fluid. Denote by $B_r$ the ball of radius $r$ about a chosen center and write $S_r=\partial B_r$. Fix
$$
     0<s<R_0<R,\qquad \lambda_1(B_s)>1,\qquad
                  \tau>0,\qquad 0<\gamma\le1 ,
$$
where $\lambda_1$ is the first Dirichlet eigenvalue of $-\Delta$. For $D\subset B_{R_0}$ define $h_D$ to be zero in $D$, one on $S_R$ and harmonic in between. Write
$$
     \bar h_D(r)=\operatorname{avg}_{\omega\in S_1} h_D(r\omega).
$$

**Theorem.** There is an $\varepsilon>0$ depending only on the fixed parameters and dimension such that
$$
 \int_{B_s} h_D\ge\tau,\qquad
 \|h_D-\bar h_D(|\cdot|)\|_{L^2(B_R)}<\varepsilon                 \tag{1}
$$
imply identification of $D$ against every admissible competitor by the two full complex far fields for any prescribed pair satisfying
$$
                 1-(d_1\cdot d_2)^2\ge\gamma^2 .                  \tag{2}
$$

The small ball $B_s$ is a place to test $h_D$. It need not contain the solid. The outer radius $R_0$ can be arbitrarily large, and no enclosing ball is prescribed for the competitor. Unlike the [single spherical layer criterion](one-wave-from-a-nearly-radial-harmonic-function.md), (1) allows the entire radial dependence to be unknown. The two directions play a specific role in Section 3.

## 1. What a radial limit implies

Suppose there are counterexamples $D_j,E_j$ with $\varepsilon\downarrow0$. Write $h_j=h_{D_j}$. Comparison of the Dirichlet energy with a fixed cutoff zero on $B_{R_0}$ and one at $S_R$ gives a uniform $H^1$ bound. Pass to a weak $H^1$ and strong $L^2$ limit $h$. The spherical averaging operator is an orthogonal projection in $L^2(B_R)$, so $h$ is radial. The incident directions can be taken to converge to $d_1,d_2$ still satisfying (2).

The function $0\le h\le1$ is subharmonic since each zero extension $h_j$ is subharmonic by the sign of the normal derivative on its solid. On $0<r<R$ it has a continuous representative and $r^{n-1}h'$ is nondecreasing, in the sense of distributions. The latter is nonnegative since a negative value would force unboundedness at zero by integration. Thus $h$ is nondecreasing and locally Lipschitz at positive radii. It is harmonic for $r>R_0$ within the ball and one at $R$. There is a $b\in[0,s)$ such that $h>0$ for $r>b$ and $h=0$ for $0<r<b$, the strict upper bound following from (1). In particular,
$$
          |D_j\setminus B_{b+\delta}|\to0\quad(\delta>0),\qquad
          \limsup |D_j|\le |B_b|<|B_s| .                         \tag{3}
$$
Here $B_0$ has volume zero.

Consider total fields $U_j$ for $D_j$, extended by zero in the material, for either incident direction and with a possible scalar factor on the incident wave converging to $A$. Assume for the moment local weak $H^1$ and strong $L^2$ convergence to $U$. As in [the harmonic subtraction identity](one-wave-from-a-nearly-radial-harmonic-function.md#1-the-limiting-equation), for every smooth test $\varphi$ compactly supported in $B_R$ we have
$$
          \int\big((h\nabla U-U\nabla h)\cdot\nabla\varphi
                                           -hU\varphi\big)=0 .
$$
On $b<r<R$, taking $\varphi=f/h$ locally gives the equation with radial coefficient $\Delta h/h$. Specifically, let $u$ be any spherical harmonic coefficient of $U$ of degree $l$, put $L_l=l(l+n-2)$ and define the nonnegative locally finite measure
$$
         d\mu=h^{-1}d(r^{n-1}h')\quad(b<r<R),
$$
extending by zero beyond $R_0$ where $h$ is already harmonic. On $(b,\infty)$ the equation is
$$
      d(r^{n-1}u')=(L_l r^{n-3}-r^{n-1})u\,dr+u\,d\mu .            \tag{4}
$$
This follows by testing against the conjugate harmonic times a smooth radial test divided by $h$, integrating the $h'$ term by parts in radius. The coefficient $u$ is locally $H^1$ at every positive radius, hence continuous there. In the outer free region the limiting incident part is $A e^{ix\cdot d_i}$ with outgoing remainder by exterior representation. Equation (4) allows atoms, with $u$ continuous and $r^{n-1}u'$ jumping by $u$ times the atom. Its Cauchy data determine the solution on compact subintervals. Indeed integrate the two first order equations starting with zero data. On a short interval $\sup |u|$ is bounded by the interval length times a local constant times $\sup |r^{n-1}u'|$, which is in turn bounded by a fixed local measure mass times $\sup |u|$. Subdivision proves uniqueness in both directions.

**The inner endpoint.** If $b>0$ we claim $u(b)=0$ for every such limit. For $f$ compactly supported in $B_R$ and vanishing on $D_j$ the harmonic equation gives
$$
       \int |f|^2\frac{|\nabla h_j|^2}{(h_j+\rho)^2}
                               \le4\int|\nabla f|^2,\quad \rho>0 . \tag{5}
$$
Test by $|f|^2/(h_j+\rho)$ and use Cauchy–Schwarz, first for bounded $f$, then by truncation. Use $f=\chi U_j$ with a cutoff equal to one near $S_b$. For fixed $\rho$ the vector on the left before squaring converges in distributions to $\chi U\nabla h/(h+\rho)$, by weak gradient convergence and strong $L^2$ convergence of the other factor. Lower semicontinuity followed by $\rho\downarrow0$ gives, for some $\delta>0$,
$$
           \int_b^{b+\delta}|u|^2 |h'/h|^2\,dr<\infty .
$$
Since $\log h\to-\infty$ at $b$ from the right, its derivative cannot even be absolutely integrable there. Continuity proves the claim.

For any fixed coefficient $u$ there are radii $t\downarrow b$ outside the atoms with
$$
                  t^{n-1}\overline{u(t)}u'(t)\to0.                \tag{6}
$$
For $b>0$, $|u(t)|\le (t-b)^{1/2}\|u'\|_{L^2(b,t)}$ and one may take $(t-b)|u'(t)|^2\to0$. For $b=0$, Hardy's inequality applied to a cutoff times $U$ in $n\ge3$ gives $\int_0^\delta |u|^2 r^{n-3}\,dr<\infty$. Cauchy–Schwarz shows the absolute value in (6) integrable against $dt/t$, giving the sequence. We take Lebesgue points throughout.

Multiplying (4) by $\bar u$ shows $r^{n-1}\Im(\bar u u')$ is constant, hence zero by (6). A purely outgoing coefficient in the outer region consequently vanishes by the nonzero flux of an outgoing Hankel mode. Equation (4) propagates this vanishing to $r>b$. In particular when $A=0$ the limit vanishes there. Also for fixed $A$ the coefficients for $r>b$ are unique among solutions of (4) with the indicated incident part, local $H^1$ energy through the inner endpoint and zero trace at $b$ if $b>0$. Apply the same argument to their difference, which also satisfies (6).

**Compactness.** For unit incident waves the assumed local bounds always hold along this sequence. Otherwise normalize by a diverging $H^1(B_{R+1})$ norm as in [Section 1 of the single layer argument](one-wave-from-a-nearly-radial-harmonic-function.md#1-the-limiting-equation). Interior estimates near $S_R$ and exterior representation bound the normalized fields on all larger fixed balls. A subsequence converges as above with $A=0$, leaving $U$ supported in $\overline B_b$. For a real cutoff $\chi$ equal to one on $B_{R+1}$, testing with $\chi^2\overline U_j$ gives
$$
         \int|\nabla(\chi U_j)|^2
                        =\int(\chi^2+|\nabla\chi|^2)|U_j|^2 .
$$
Thus $\int|\nabla U|^2\le\int|U|^2$. But $U\in H^1_0(B_s)$ and $\lambda_1(B_s)>1$, so $U=0$. The same identity now contradicts the normalization. We obtain simultaneous convergence for the two unscaled fields to $U_1,U_2$, with $A=1$, also almost everywhere after extraction. There is a uniform $O(r^{-(n-1)/2})$ bound on their scattered parts and those of the sequence at large radius by exterior representation.

## 2. Angular analyticity at each radius

For either field, uniqueness of the radial coefficients shows that the restriction to $S_r$, $r>b$, is invariant under all orthogonal transformations fixing its incident direction. Indeed rotation preserves the measure, equation, endpoint conditions and incident wave. This conclusion requires no symmetry of any individual $D_j$.

We give the regularity argument because the radial measure can be singular. Fix $T>b$. For $l$ large put $\alpha=l/2$, so $L_l-r^2\ge\alpha(\alpha+n-2)$ throughout $b<r\le T$. From (4), (6) and positivity of $\mu$ we obtain almost everywhere
$$
 \begin{aligned}
 r^{n-1}\Re(\bar u u')(r)
   &\ge\int_b^r \big(|u'|^2 t^{n-1}+\alpha(\alpha+n-2)|u|^2t^{n-3}\big)\,dt\\
   &\ge\alpha r^{n-2}|u(r)|^2 .                                 \tag{7}
 \end{aligned}
$$
For the second step expand $\int |u'-\alpha u/t|^2t^{n-1}\,dt$. The lower endpoint term vanishes at $b>0$ by the trace condition. At zero take the sequence in (6) also satisfying $t^{n-2}|u(t)|^2\to0$, possible by the same integrability against $dt/t$. The first inequality uses integration from this sequence, dropping nonnegative measure integrals.

It follows that $r^{-2\alpha}|u(r)|^2$ is nondecreasing. In particular
$$
          |u(r)|\le (r/T)^{l/2}|u(T)|\qquad (b<r<T).               \tag{8}
$$
If such a coefficient vanishes at $r$, it vanishes inward to $b$, hence everywhere by (4). Every sufficiently high degree has a nonzero coefficient since the incident plane wave has a nonzero incoming component in that degree, which the outgoing remainder cannot cancel.

For clarity, on each compact interval in $b<r<\infty$ write the resulting zonal expansion as
$$
             U_i(r\omega)=F_i(r,\omega\cdot d_i),\qquad
             F_i(r,z)=\sum_{l\ge0}a_{il}(r) P_l(z) ,              \tag{9}
$$
where $P_l$ is the degree $l$ zonal polynomial normalized by $P_l(1)=1$. By the spherical harmonic addition formula its supremum on $[-1,1]$ is one and $|a_{il}(T)|\le C(1+l)^{(n-2)/2}\|U_i(T\cdot)\|_2$. On $|z|\le M$ one has $|P_l(z)|\le C_M^{l+1}$, for example by the finite Fourier series of $P_l(\cos t)$ and the quadratic equation for $e^{it}$. Choose $T$ so large that $C_M\sqrt{r/T}<1$ uniformly on the chosen interval. Then (8) gives uniform convergence there for $|z|\le M$. Thus $F_i$ is continuous in radius and entire in $z$ for every $r>b$. It is never identically zero in $z$ by the incoming coefficients. In particular each field vanishes on a set of surface measure zero on each sphere.

## 3. Use of both waves and conclusion

At each fixed $r>b$ the simultaneous zeros of (9) on the unit sphere satisfy
$$
          \omega\cdot d_1=t_1,\qquad \omega\cdot d_2=t_2,          \tag{10}
$$
with each $t_i$ drawn from a finite set, the zeros in $[-1,1]$ of $F_i(r,\cdot)$. By (2) each pair determines an affine plane of codimension two. Its intersection with $S_1$ is empty, a point, or an $(n-3)$-sphere. Deleting finitely many such sets leaves the sphere path connected. For example, join two remaining points by shortest geodesics to a third point. For either endpoint the directions of geodesics meeting the deleted sets before the antipode have surface measure zero in the sphere of tangent directions by smooth radial projection on compact pieces away from the endpoint and antipode. Thus a third point avoiding both exceptional sets and both antipodes exists.

As in [the single layer comparison](one-wave-from-a-nearly-radial-harmonic-function.md#3-comparison-with-any-other-obstacle), the far bound confines $E_j$ to one fixed ball. Let $G_j$ be the unbounded common exterior. The two pairs of fields agree there. If $E_j\subset D_j$, a component of $\operatorname{int}D_j\setminus E_j$ carries a nonzero Dirichlet eigenfunction at eigenvalue one, by restricting the field for $E_j$. By Faber–Krahn its volume exceeds $|B_s|$, contradicting (3). Otherwise take a component $\Omega_j$ of $(\mathbb R^n\setminus D_j)\setminus\overline G_j$ containing an interior point of $E_j$ outside $D_j$. The two fields for $D_j$ vanish on its boundary and restrict to nontrivial Dirichlet eigenfunctions by continuation and the truncation argument in the cited comparison. In particular $|\Omega_j|>|B_s|$.

Write $W_i$ for simultaneous weak $H^1$, strong $L^2$ and almost everywhere limits of the two restrictions extended by zero. Their supports lie in a fixed ball. Choose $\delta>0$ with $b+\delta<s$. Since $|\Omega_j\setminus B_{b+\delta}|\ge |B_s|-|B_{b+\delta}|>0$ and $U_1$ is nonzero almost everywhere there, $W_1$ cannot vanish almost everywhere outside $B_{b+\delta}$. Otherwise the indicators of these sets tend to zero almost everywhere, contradicting bounded support and the volume estimate.

In the open set $r>b$ off the simultaneous zeros put
$$
               Q=\frac{W_1\overline{U_1}+W_2\overline{U_2}}
                              {|U_1|^2+|U_2|^2}.
$$
This is locally $H^1$ since $U_i$ are continuous and locally bounded there, $|W_i|\le|U_i|$ and the denominator is locally bounded below. It takes values zero or one almost everywhere by convergence of the same indicators for both fields. Its gradient therefore vanishes. It has a locally constant representative. Each sphere minus the common zeros is nonempty and connected by (10), so this representative has a single value on it. The value is locally constant in $r$ since at any one nonzero pair on the sphere continuity gives a radial interval still avoiding common zeros at that angle. The value is thus constant throughout $b<r<\infty$, and zero by compact support. This contradicts the preceding conclusion for $W_1$ and proves the theorem.

## 4. Examples filling a ball

Fix an arbitrary continuous radial function $q\ge0$, supported in $B_{R_0}$ and not identically zero. Use the cubic grid of side $\eta$ and center $x_i$ for each cube $C_i$. For each $m_i=\int_{C_i}q>0$ place a solid ball of radius $\rho_i$ at $x_i$ with
$$
        \rho_i^{2-n}=(\eta/4)^{2-n}
                                  +(n-2)|S_1|/m_i .               \tag{11}
$$
For sufficiently small $\eta$ these disjoint balls lie inside $B_{R_0}$. Their union is identified by any prescribed pair satisfying (2) for all sufficiently small $\eta$ depending on $q$ and the fixed parameters, with a suitable fixed $\tau>0$. In particular $q$ can be positive throughout an arbitrarily large inner ball.

To check this let $\psi_\eta$ equal zero on the balls, one outside their concentric cells of radius $\eta/4$ and harmonic in the intervening annuli. Equation (11) gives Dirichlet energy $\sum m_i=\int q$. Poincaré applied to $1-\psi_\eta$ on each cell gives $\|1-\psi_\eta\|_2=O(\eta)$ even though the total volume of the cells need not shrink. For $f\in H^1(B_R)$ vanishing in the solid we have
$$
 \int\nabla\psi_\eta\cdot\nabla f
   =\sum_i m_i\operatorname{avg}_{\partial B_{\eta/4}(x_i)}f
   =\int qf+O(\eta)\|\nabla f\|_2 .
$$
For the error subtract the cube mean in both terms. The surface average after subtraction is bounded by $C\eta^{1-n/2}\|\nabla f\|_{L^2(C_i)}$ by scaling the trace and Poincaré inequalities, while $m_i\le\|q\|_\infty\eta^n$. By Poincaré the absolute value of the volume term is at most $C\|q\|_\infty\eta^{1+n/2}\|\nabla f\|_{L^2(C_i)}$. Sum by Cauchy–Schwarz.

As in [the surface example](one-wave-from-a-nearly-radial-harmonic-function.md#4-examples-at-every-fixed-finite-strength), test the equation for $h_D$ with $\psi_\eta\varphi$ and this identity with $f=h_D\varphi$. Subtraction shows every subsequential limit solves $-\Delta h+qh=0$ with outer value one. Uniqueness, rotation invariance and the strong maximum principle give a positive radial limit, so (1) holds for any fixed $\tau<\int_{B_s}h$ and small enough $\eta$. The same thin-tube argument as for the surface example permits connected solids as well.

**What worked.** The harmonic test recovers a radial ordinary differential equation wherever its limit is positive. Estimate (5) supplies a missing endpoint condition. Two directions then remove the possibility of an entire separating latitude even when each field separately has angular zeros.

**What did not follow.** For opposite directions (10) can reduce to one equation. In dimension two even finitely many common zeros on a circle can disconnect it. The proof gives no fixed tolerance for arbitrary obstacles lacking (1), and no uniformity as $\gamma$ or $\tau$ tends to zero. The [checks](check_angular_variation.py) test the radial square completion, the codimension calculation and the energy scaling of the examples.
