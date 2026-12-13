# How large a region must contain additional components in the two-wave construction?

Consider the planar [circular example with four independent real modes](two-prescribed-annulus.md). We allow extra sound-soft material between the two walls. It can have arbitrarily many components, can occupy positive area and need not converge to finitely many points.

**Result.** If the two complete patterns agree along a sequence approaching the circular illuminations and walls, then every fixed compact region strictly between the circles that contains all limiting extra material and has connected complement in the annulus must support at least **four independent low-frequency modes**, in the precise sense of (2) below. This is a necessary condition on the *location of the extra material*. It is separate from the multiplicity-four condition on the fluid between the walls.

In particular, the added components cannot approach a finite collection of arcs of area zero leaving the annulus connected, or be confined to one sufficiently small disk anywhere in the open annulus. The proof has two parts. All four real fields are used to exclude concentration of energy at the additional material. A loop followed repeatedly then rules out additional material of arbitrarily small capacity, even when it is distributed over the whole region.

## 1. Setup and statement

Scale to $k=1$. Take $0<a<b$ and a positive integer $n>1$ for which the radial Dirichlet levels of orders $1$ and $n$ on the annulus $\Omega=\{a<|x|<b\}$ are respectively the second and first at eigenvalue 1. The [crossing construction](two-prescribed-annulus.md) gives such radii for $n=20$. For $m=1,n$ use real $c_m,s_m$ with $c_m^2+s_m^2=1$ and

$$
 \begin{aligned}
 Z_m&=c_mJ_m+s_mY_m,\qquad Z_m(a)=Z_m(b)=0,\\
 p_m^0&=(c_m+i s_m)J_m(r)e^{im\theta},\qquad
 u_m^0=Z_m(r)e^{im\theta}.
 \end{aligned}
\tag{1}
$$

The outgoing correction $-i s_m H_m^{(1)}(r)e^{im\theta}$ gives $u_m^0$ for either central disk. We may take $Z_n>0$ on $(a,b)$ and $Z_1$ positive next to $a$.

Let $K_j,W_j$ be filled radial graphs approaching the disks of radii $a,b$ in $C^2$. Add nonempty material $B_j$ strictly between the graphs, consisting of any finite number of smooth sound-soft components with disjoint closures. Require $K_j\cup B_j$ to have connected exterior. Suppose $J\subset\Omega$ is compact, $\Omega\setminus J$ is connected, and $\sup_{x\in B_j}\operatorname{dist}(x,J)\to0$. We can use any such containing set, whether or not all its points are approached.

For a fixed $L>b^2/a$ let $p_{m,j}$ be regular Helmholtz solutions on $\overline B_L$ converging uniformly to $p_m^0$. Write $u_{m,j}$ for the total fields of $K_j\cup B_j$ with these inputs and outgoing central corrections. Suppose both vanish on $\partial W_j$ for every $j$. This is necessary for equal patterns in a comparison with $W_j$ and a common array outside $\overline B_L$, when the actual regular inputs including the array's contribution satisfy the stated convergence. It is also a purely local illumination condition. Neither relative rates of convergence nor bounds on the number, shape or spacing of the added components are imposed.

**Theorem.** There is a four-dimensional real subspace $V$ of $H^1_0(\Omega)$ such that every $v\in V$ satisfies

$$
 v=0\ \text{almost everywhere outside }J,\qquad
                  \int_\Omega|\nabla v|^2\le\int_\Omega |v|^2 .
\tag{2}
$$

Thus any open neighborhood of $J$ must have fourth Dirichlet eigenvalue at most 1 by the min-max principle. For instance a containing disk of radius less than the first positive zero $j_{2,1}$ of $J_2$ is impossible, since the fourth eigenvalue on a disk of radius $R$ is $j_{2,1}^2/R^2$. Another example is a containing strip of width $<\pi$, by the one-dimensional Poincaré inequality. Zero area is enough to preclude (2) regardless of diameter. At general $k$ divide these lengths by $k$.

## 2. Four possible losses of energy

Extend the real and imaginary parts of the two fields by zero from $W_j\setminus\overline{K_j\cup B_j}$ to a fixed larger disk. Write $T_j\alpha$ for their real linear combination with coefficients $\alpha\in\mathbb R^4$ and $T_0\alpha$ for the analogous combination from (1) extended by zero from $\Omega$. Set

$$
               Q(v)=\int (|\nabla v|^2-|v|^2).
$$

All integrals here are over the fixed larger disk. The zero traces and the equation give $Q(T_j\alpha)=0$. Choose an orthonormal basis of the four-dimensional graph

$$
                 \{(\alpha,T_j\alpha):\alpha\in\mathbb R^4\}
$$

in $\mathbb R^4\oplus L^2$. This normalization allows the fields for bounded inputs to become large. The four function entries are bounded in $H^1$ by the energy identity. Pass to a subsequence with all coefficients converging and all function entries converging strongly in $L^2$ and weakly in $H^1$. The limiting pairs are still orthonormal. Denote their span by $\mathcal P$. For any fixed combination of these bases write the convergence as

$$
                 (\alpha_j,T_j\alpha_j)\longrightarrow(\alpha,u).
$$

Then $u\in H^1_0(\Omega)$, since it is zero off the closed annulus, and $Q(u)\le0$. We claim

$$
                           u=T_0\alpha\quad\text{on }\Omega\setminus J.
\tag{3}
$$

To see this, use the actual fields on a collar crossing the outer circle, without zero extension on its outer side. Outside $W_j$ the outgoing correction is precisely the one for $W_j$ at the same input, by the zero trace and uniqueness. These fields converge there to (1) on compact subsets outside $b$, and are uniformly bounded in $L^2$ up to the moving graphs by the exterior layer representation on $C^2$ graphs. For the latter bound the densities stay bounded in the combined layer equation. On a local chart at normal distance $s$ the single layer is integrable uniformly, and the double layer is bounded by a constant times $1+s/(s^2+t^2)$ in local tangential distance $t$ up to integrable logarithms. See the [continuity argument](two-prescribed-finite-receivers.md), Section 2. Inside $W_j$ we already have the normalized $L^2$ bound. The actual fields solve the homogeneous equation across the collar. Interior estimates and agreement on its outer part therefore identify the inner limit as (1) with coefficients $\alpha$. On compact subsets of $\Omega\setminus J$ the equation likewise holds for large $j$. Connectedness proves (3).

Put $w=u-T_0\alpha$. The cross term in $Q$ between $w$ and $T_0\alpha$ is zero since $T_0\alpha$ is a Dirichlet eigenfunction on $\Omega$ or zero. Hence $Q(w)=Q(u)\le0$. If the map $(\alpha,u)\mapsto w$ is injective on $\mathcal P$ we have (2).

Assume for contradiction that (2) fails. Some nonzero pair in $\mathcal P$ has $u=T_0\alpha$. In particular $\alpha\ne0$ and $F=T_0\alpha$ is nonzero by angular independence. For this combination the convergence to $F$ is **strong in $H^1$**, since the gradient norms converge by $Q(T_j\alpha_j)=Q(F)=0$ and strong $L^2$ convergence.

## 3. Why recovery of one combination recovers all four

On every compact subset of $\Omega$ on which $F$ is nonzero, one can make cutoffs equal to one on the added material there with $H^1$ norms tending to zero. Indeed take a test function $\chi$ supported where $F$ is bounded away from zero, equal to one near the compact subset. Then

$$
                  \chi(1-T_j\alpha_j/F)\longrightarrow0
                    \quad\text{in } H^1
\tag{4}
$$

and it is one on the indicated material. This allows the equation for **any** other normalized combination to pass to the limit on $\{F\ne0\}$ in the annulus. For a test function supported there multiply it by one minus (4), with $\chi=1$ near its support. The new test vanishes on the added material, is supported away from the moving main walls, and converges strongly in $H^1$ to the original test. Weak convergence gives the claim.

Every point with $F\ne0$ can be joined along its radius to one of the two collars without meeting another zero. In fact $F/Z_n$ along a ray is affine in $Z_1/Z_n$, which is strictly decreasing. To verify this, set $D=r(Z_1'Z_n-Z_1 Z_n')$. The radial equations give

$$
            D'=(1-n^2)Z_1 Z_n/r,\qquad D(a)=D(b)=0 .
$$

Since $Z_1$ changes sign once from positive to negative, $D$ is negative in the interior. This proves the assertion including a ray where $F/Z_n$ is constant and nonzero.

For every limiting pair (3) already gives agreement on both collars. The radial paths and unique continuation now give agreement wherever $F\ne0$ in $\Omega$. The remaining zero set has area zero, directly by the radial description apart from the finitely many possible identically zero rays. Thus $u=T_0\alpha$ for **all** pairs in $\mathcal P$. Their coefficient vectors form a basis, as the pairs are independent. Gradient norms converge for the four basis elements, and the coefficient matrices have bounded inverses converging to the limiting inverse. Consequently the original four real fields, with their zero extensions, converge strongly in $H^1$ to their reference fields.

## 4. Measuring the effect of distributed material

Use the field of order $n$ only from now on. Write $u_j=u_{n,j}$ for the actual field, extended by zero through $B_j$, and $u_0=u_n^0$ in the annulus. Let $\widetilde u_j$ be the total for $K_j$ alone at the same input. Fix a smooth open neighborhood $D$ of $J$ compactly contained in $\Omega$. All the added material is in a fixed compact subset of $D$ for large $j$. We can choose $D$ within any prescribed neighborhood of $J$. On $\overline D$, $\widetilde u_j\to u_0$ with all derivatives by ordinary continuous dependence for the main wall. Since $u_0$ is nowhere zero in $\Omega$, a cutoff as in (4) using $u_j/u_0$ and taking the real part shows that

$$
 C_j=\min\left\{\int_D(|\nabla c|^2+c^2):
           c\in H^1_0(D;\mathbb R),\quad c=1\text{ on }B_j\right\}
                         \longrightarrow 0 .
\tag{5}
$$

Equality on the open solids means almost everywhere. Each $C_j>0$ since the added material is nonempty. Denote the minimizer by $c_j$. Write $a_+$ and $a_-$ for the bilinear forms on $D$ with integrands $\nabla f\cdot\nabla g+fg$ and $\nabla f\cdot\nabla g-fg$ respectively, extended complex bilinearly.

The minimizer exists by Hilbert space projection. It is also the minimizer for $c\ge1$ on $B_j$ by truncation at 1. Therefore $a_+(c_j,\phi)$ is nonnegative on nonnegative test functions and zero on $H^1_0(D)$ functions vanishing on $B_j$. It is a positive measure supported on $\overline B_j$. Its mass is $C_j$, by testing with a smooth cutoff equal to one there and subtracting $c_j$. Write this measure as $C_j\mu_j$ and pass to a subsequence on which the probability measures $\mu_j$ converge weakly to $\mu$ supported on $J$. Also

$$
              \|c_j\|_{H^1}=\sqrt{C_j},\qquad
              \|c_j\|_{L^2}=o(\sqrt{C_j}).
\tag{6}
$$

Indeed $c_j/\sqrt{C_j}$ tends weakly to zero by testing $a_+$ against smooth functions, and the embedding into $L^2$ is compact.

Let $v_j=u_j-\widetilde u_j$ on $D$. Its source $q_j=(\Delta+1)v_j$ is the complex normal derivative of $u_j$ on the added boundaries, normal pointing into the fluid, times arclength. For any smooth $\phi$ compactly supported in $D$,

$$
 \langle q_j,\phi\rangle=-a_-(v_j,c_j\phi),\qquad
 |\langle q_j,\phi\rangle|
       \le C\sqrt{C_j}\|v_j\|_{H^1(D)}\|\phi\|_{C^1}.
\tag{7}
$$

The first identity holds because $(1-c_j)\phi$ has zero trace at every added wall and the source vanishes off those walls. A fixed cutoff near the material lets us apply this to smooth kernels.

We need the bound $\|v_j\|_{H^1(D)}=O(\sqrt{C_j})$. Away from $J$, on fixed compact sets in the annulus, the field and its derivatives are bounded by $C\sqrt{C_j}\|v_j\|_{H^1(D)}$. Indeed, as in [the source formula (6)](shrinking-components-between-the-walls.md), the difference field is the outgoing potential $-\Phi_1*q_j$ and its outgoing correction on $K_j$. Use (7) with a cutoff near $J$ missing the observation set and separated from $K_j$, and the uniformly bounded main-wall solve. In particular the estimate holds near $\partial D$.

If the desired bound failed, pass to a subsequence with $A_j=\|v_j\|_{H^1(D)}$ and $A_j/\sqrt{C_j}\to\infty$. Then $v_j/A_j$ has norm one, vanishes in the limit near $\partial D$, and by (7) any weak limit solves the homogeneous equation throughout $D$. Thus the limit is zero by continuation, and the normalized fields tend strongly to zero in $L^2$. Choose a fixed real cutoff $\eta$ in $D$, one near $J$. In the weak equation off the added material use the test

$$
              \eta^2(\bar v_j+c_j\overline{\widetilde u_j})/A_j .
$$

It vanishes on $B_j$ since $v_j=-\widetilde u_j$ there. The correction involving $c_j$ tends to zero in $H^1$ by (6). Testing the equation for $v_j/A_j$ gives $\|\eta\nabla(v_j/A_j)\|_{L^2}\to0$ by the strong $L^2$ convergence. This and the estimate away from $J$ contradict norm one. This proves the bound.

We can now normalize (7) by $C_j$ itself. In fact

$$
 \begin{aligned}
 \langle q_j,\phi\rangle
    &=-a_+(c_j,v_j\phi)+o(C_j)\\
    &=a_+(c_j,\widetilde u_j\phi)+o(C_j)
      =C_j\int\widetilde u_j\phi\,d\mu_j+o(C_j).
 \end{aligned}
\tag{8}
$$

To check the first line, the difference of the two forms involves $c_j\nabla v_j\cdot\nabla\phi$, $v_j\nabla c_j\cdot\nabla\phi$ and $c_j v_j\phi$. Integrate the middle term by parts to put $c_j$ in $L^2$ without a derivative. Each term is $o(C_j)$ by (6) and the bound for $v_j$. The second line uses that $(v_j+\widetilde u_j)\phi$ vanishes on $B_j$. The remainders are uniform on bounded $C^2$ sets of tests with fixed compact support.

In particular, writing $U_0=(\Re u_0,\Im u_0)^T$ and $\mathbf q_j=(\Re q_j,\Im q_j)^T$ as real densities, we have

$$
                  \mathbf q_j/C_j\ \longrightarrow\ U_0\,\mu
\tag{9}
$$

against smooth kernels near $J$. The statement for complex tests follows by applying the real assertion to their real and imaginary parts. Convergence is uniform for compact families in $C^2$, by (8) and weak convergence of the measures. This is the step that permits arbitrarily many components distributed around $J$.

## 5. Repeating the continuation around all the added components

In the independent coordinates $z=x_1+ix_2$, $v=x_1-ix_2$, let $U_j$ be the complexification of the two real components of $u_j$ in its fluid. We work near the graph

$$
                         v=S(z)=b^2/z.
$$

Use the following closed path in $z$, starting on $|z|=b$. Go to a circle just inside $b$ enclosing $J$ and traverse it positively. Go through $\Omega\setminus J$ to a circle just outside $a$ enclosing no point of $J$ and traverse that circle negatively. Retrace the connecting paths back to the start. This is possible by connectedness. Keep both circles a fixed positive distance from $J$ and the inner wall. Thus for large $j$ the path winds once around every added component and zero times about the main solid. The path $S(z)$ stays in $b\le |v|<b^2/a<L$ and has total winding zero about all the conjugate sources, since its winding about zero is zero.

On a finite chain of small disks along the graph, $U_j$ on the first traversal converges with its first derivatives to the continuation of $U_0$. For this, use (9) on the potential of the added sources, together with the regular-input series and the main-wall layer representation in [Section 4 of the shrinking-component proof](shrinking-components-between-the-walls.md). The coordinate paths stay a positive distance from the respective source projections, so on each chosen passage the kernels with a cutoff near $J$ are smooth with bounded derivatives. For logarithms the sum on the physical initial slice is the real logarithm of squared distance. Continuing along the fixed path gives smooth functions of the source point by integrating the derivatives of the logarithms. This works also on a disconnected neighborhood of $J$.

After one turn the exact change, as in [(8) of that proof](shrinking-components-between-the-walls.md), is

$$
 \begin{aligned}
 \Delta_j(z,v)&=\frac i2\int J_0\!\left(\sqrt{(z-\xi)(v-\bar\xi)}\right)
                                     \,d\mathbf q_j(\xi),\\
 \Delta_j/C_j&\longrightarrow (i/2) M(z,v),\\
 M(z,v)&=\int J_0\!\left(\sqrt{(z-\xi)(v-\bar\xi)}\right)
                                     U_0(\xi)\,d\mu(\xi).
 \end{aligned}
\tag{10}
$$

Here $U_0(\xi)$ in the integral is the physical vector. The Bessel expression is entire in the squared distance. Thus $\Delta_j$ is entire in both variables and the normalized convergence is locally uniform with derivatives. There is **exactly the same increment on every turn**.

Write $U_0^+=U_{0,1}+iU_{0,2}$ for the indicated combination of the two continued components, and similarly for $U_j,\Delta_j,M$. On the graph the limiting vector vanishes and

$$
          (U_0^+)_v(z,S(z))=Z_n'(b)(z/b)^n z/(2b)\ne0 .
\tag{11}
$$

Indeed $U_0^+=Z_n(\sqrt{zv})(z/\sqrt{zv})^n$ with $\sqrt{zv}=b$ on this graph. The complex combination $U_j^+$ thus has a unique nearby zero as a function of $v$ on each of the fixed small disks. Near the starting point this is a **common** zero of the two components since the physical outer wall supplies accumulating zeros and the identity theorem applies.

Now take any integer $l$ with $0\le l C_j\le t_0$ for a sufficiently small fixed $t_0>0$. On traversal number $l+1$ the field on each disk is the first determination plus $l\Delta_j$. Equations (10)–(11) ensure a unique nearby simple root of the plus combination, uniformly throughout all these traversals. More explicitly, on a finite chain take small circles in $v$ about the reference graph with a strict lower bound for the plus combination on their edges and with exactly one simple root inside. Shrink the disks in $z$ and then $t_0$ to preserve these properties and ensure uniqueness on overlaps. Roots on successive passages agree at their common end by the change-of-branch formula. The other component vanishes along these roots by continuation from the starting germ. The estimates do not accumulate iteration errors because the branch after $l$ turns is known exactly.

On a small starting disk take $l=\lfloor t/C_j\rfloor$ and let $j\to\infty$. For every $0\le t<t_0$ we get a common zero

$$
                  (U_0+it M/2)(z,S_t(z))=0
\tag{12}
$$

with $S_0=S$. The nearby simple root of the plus combination depends holomorphically on complex $t$ near zero, so (12) holds for complex $t$ there by the identity theorem. This continuum of zeros gives more information than the first variation of the root.

## 6. The limiting source would have only finitely many angular orders

If $M(z,S(z))$ vanishes identically on the starting disk, its two physical components vanish on the circle $|x|=b$ by analyticity. Both are entire regular Helmholtz fields. Their angular expansions therefore contain only orders $l$ with $J_{|l|}(b)=0$, finitely many by the large-order leading term of the Bessel series at fixed $b$.

Otherwise at a point with $M(z,S(z))\ne0$, differentiation of (12) gives $\partial_t S_t|_{t=0}\ne0$. Thus the points $(z,S_t(z))$ fill an open subset in the two complex coordinates. There $\det(U_0,M)=0$ by (12). Analyticity gives the same identity on the physical annulus. In physical polar coordinates this says

$$
             M(r,\theta)=g(r,\theta)(\cos n\theta,\sin n\theta)^T.
$$

Apply $\Delta+1$ and project onto $(-\sin n\theta,\cos n\theta)^T$. The result is $2n\,\partial_\theta g/r^2=0$. Hence $M$ has only angular order $n$ in this case. In both cases the angular restriction extends throughout the plane by analyticity.

For each component consider the outgoing potential

$$
           w_\ell(x)=\int\Phi_1(x-\xi)U_{0,\ell}(\xi)\,d\mu(\xi),
                     \qquad \ell=1,2 .
$$

Its far field is a nonzero constant times the angular function
$\int e^{-i\hat x\cdot\xi} U_{0,\ell}(\xi)\,d\mu(\xi)$. The circular average of that function against $e^{i\hat x\cdot x}$ is exactly $M_\ell$ on the real slice, by the integral formula for $J_0$. Taking angular Fourier coefficients multiplies each coefficient by $i^{|l|}J_{|l|}(r)$, which is not identically zero in $r$. Thus the far field also has finite angular support.

It follows from the outgoing expansion that $w_\ell$ agrees outside a large disk with a finite sum of outgoing cylindrical modes centered at zero. By connectedness of $\Omega\setminus J$ this identity continues to a punctured neighborhood of zero. The potential is regular at zero, whereas no nontrivial finite sum of those modes is regular there, as is seen separately in each angular coefficient from the singular term of $H_{|l|}^{(1)}$. Thus $w_\ell$ vanishes off $J$. Here we used that the complement of $J$ in the whole plane is connected as well.

Finally, $(\Delta+1)w_\ell=-U_{0,\ell}\mu$. Test this identity with a smooth compactly supported function in $\Omega$ equal to $U_{0,\ell}$ on a neighborhood of $J$. The potential is supported on $J$ and the test solves the homogeneous equation there, so

$$
           \int U_{0,\ell}^2\,d\mu=0,\qquad
           \int |Z_n(|\xi|)|^2\,d\mu(\xi)=0
$$

after summing the two identities for the second equality. This contradicts the positive minimum of $|Z_n|$ on $J$ and the unit mass of $\mu$. It completes the proof of (2). $\square$

## 7. Why one linearized test would be weaker

Here is a check on the role of (12). At the verified $n=20$ crossing take an entire pair of real Helmholtz functions $M$ by defining on the physical plane

$$
 M_1+iM_2=
 \frac12\left(\frac{J_{21}(r)}{J_{21}(b)} e^{21i\theta}
             +\frac{J_{19}(r)}{J_{19}(b)} e^{19i\theta}\right).
$$

This is a test of the zero equations only. We do not require this pair to come from a positive measure in (10). On the outer circle this complex combination is $e^{20i\theta}\cos\theta$. For $U_0+tM$ the first-order motion $r=b-t\cos\theta/Z_{20}'(b)$ therefore cancels both components to first order everywhere. The factor $i/2$ of (12) is absorbed in the complex parameter.

At fixed angle project onto $(-\sin20\theta,\cos20\theta)^T$. The $U_0$ term vanishes identically in this projection for all $r$. With the above first derivative, the coefficient at $t^2$ is

$$
 -\frac{\sin\theta\cos\theta}{2 Z_{20}'(b)}
 \left(\frac{J_{21}'(b)}{J_{21}(b)}-\frac{J_{19}'(b)}{J_{19}(b)}\right).
$$

It is independent of the second derivative of the radius. The parentheses lie in $(-3.565,-3.564)$ by [interval calculation](check_distributed_components.py) at the [certified crossing](check_center_value.py). Thus at $\theta=\pi/4$ there is no common motion to second order. Allowing a complex change of angle does not change the conclusion since a nearby common zero graph can be parametrized by its angle, by the implicit function theorem at the circle. This example separates the one-turn determinant test from the full family (12).

**What worked.** If the region cannot support four independent functions as in (2), the two input fields rule out energy concentration. Repeating a closed continuation about the added components on the scale $1/C_j$ converts a small source into the family (12). This is what allows a distributed source rather than a single limiting source direction.

**Limit of the result.** The argument requires both prescribed local input limits and a compact containing set that leaves the annulus connected. It permits a counterexample to escape the test by changing these hypotheses or by using a region that supports (2). It does not establish that such a counterexample exists.
