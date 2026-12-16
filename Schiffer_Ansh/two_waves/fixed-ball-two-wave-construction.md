# Two prescribed waves, one fixed enclosing ball and arbitrarily many exact measurements

**Theorem.** Fix $k>0$ in the plane and any two distinct incident directions $d_1,d_2$, including opposites. There is a finite $R_*$ with the following property. For **every** finite family of bounded complex linear functionals $\Lambda_i$ on $C(S^1)$ and **every** $\epsilon>0$, there are two different sound-soft obstacles
$$
        D_1=A\cup K,\qquad D_2=A\cup W,\qquad
        \overline K\subset W,\qquad \overline{D_2}\subset B_{R_*}
$$
in the homogeneous medium. Write $F(\hat x,d)=u^\infty_{D_1}(\hat x,d)-u^\infty_{D_2}(\hat x,d)$. Then
$$
 \begin{aligned}
      F(\cdot,d_1)&=0,\\
      \Lambda_i F(\cdot,d_2)&=0 \quad\text{for every }i,\\
      0<\|F(\cdot,d_2)\|_\infty&<\epsilon .
 \end{aligned}                                                       \tag{1}
$$
Both obstacles have connected exteriors. The central pieces $K,W$ are strictly convex with real analytic boundaries. The common material $A$ is a finite array of disjoint disks of total perimeter below $\epsilon$, with disjoint closures separated from the central pieces. The central area difference is bounded below by a positive constant independent of the functionals and tolerance. So is the least eigenvalue of the real Gram matrix of the four quadratures of the two fields of $D_1$ on a fixed subannulus of the gap, in coordinates centered on the construction.

In particular one may prescribe arbitrarily fine finite grids of observation directions, Fourier coefficients or integrals of the second pattern. The ball is chosen **before their number or locations**. This strengthens the [finite receiver construction](two-prescribed-finite-receivers.md) and [finite linear measurement construction](finite-linear-measurements.md). It also rules out a uniform estimate tending to zero for the area of the symmetric difference in terms of the two full pattern errors alone in this fixed ball, even with the first error identically zero and a uniform perimeter bound. No compactness of the component count or curvatures is claimed. The strict inequality in (1) is important for the question about two *complete* patterns.

Scale to $k=1$, changing the final radius and tolerances by the corresponding fixed factors. We first work with the common medium from [the annular control theorem](positive-annular-control.md), then remove the medium entirely.

## 1. Central data and a symmetric form

Use the radii $a,b$ and the fields $p_j^0,w_j^0$ of that theorem, indexing the two incidences by $j=1,20$. Thus $d_1$ is used with order 1 and $d_2$ with order 20. Denote the common medium by $Q$. Use the space $X$ of regular Helmholtz fields on $\overline B_L$ with the sup norm and measure outgoing solutions by their Cauchy data on a circle $r_0$, $b<r_0<L$, as in [Section 2 of the finite receiver proof](two-prescribed-finite-receivers.md). Choose $L$ large enough for its first-wave construction, and all the auxiliary material outside $\overline B_{2L}$.

For any of the auxiliary systems below let $B_e$ be its total for the incident plane wave of direction $e$, restricted to $\overline B_L$, and $T$ its correction there for an outgoing input from the center. Use $S_D$ for the outgoing correction of the central piece $D$ alone. For sufficiently small $\|T\|$ put
$$
 R_D=(I-S_D T)^{-1} S_D,\qquad
               \mathcal D=R_{B_a}-R_{B_b}.                          \tag{2}
$$
In subscripts $B_a,B_b$ denote the disks of the given radii. The outgoing contribution from the center in response to direction $e$ is $R_D B_e$, since its regular input is $B_e+T R_D B_e$. Use the bilinear bracket
$$
      [f,v]=\int_{\partial B_{r_0}}(f\,\partial_r v-v\,\partial_r f)\,ds.
$$
For any regular input $f$ and central disk $D$, the form $[f,S_D h]$ is symmetric in $f,h$ by Green's identity. Likewise $[Tv,w]=[Tw,v]$ for outgoing inputs, using the two total fields of the auxiliary system between the circle and infinity. The potential is common and real, or the fields have common Dirichlet data zero on the auxiliary disks. Pairs of regular waves and pairs of outgoing waves have zero bracket. The Neumann series in (2) gives symmetry of $[f,\mathcal D h]$.

For the fixed circles and any auxiliary system as above, Green's identity gives
$$
       F(-e,d)=\frac{\kappa}{4i}[B_e,\mathcal D B_d],
                  \qquad \kappa=\sqrt{2/\pi}\,e^{-i\pi/4}.            \tag{3}
$$
Indeed apply it outside $r_0$ to the background total for $e$ and the difference for $d$. The regular correction on the inner circle pairs to zero with $B_e$. At infinity only the bracket of the plane wave with the outgoing difference remains. The normalization follows from $[\phi_n,\psi_l]=4i\,\mathbf1_{n+l=0}$ with $\phi_n=J_{|n|}(r)e^{in\theta}$, $\psi_n=H^{(1)}_{|n|}(r)e^{in\theta}$, as in [Section 3 of the same proof](two-prescribed-finite-receivers.md). The same formula holds with $R_K-R_W$ for the corresponding central pieces.

For the moment evaluate all quantities at the exact potential $Q$, chosen so that $\|T\|$ is as small as needed in this proof. For the two waves,
$$
           B_{d_i}+T w_j^0=p_j^0,\qquad
           R_{B_a}B_{d_i}=R_{B_b}B_{d_i}=w_j^0
                   \quad ((i,j)=(1,1),(2,20)).                    \tag{4}
$$
The kernel of $\mathcal D$ in $X$ has dimension four. In fact
$$
       \mathcal D=(I-S_{B_a}T)^{-1}
                    (S_{B_a}-S_{B_b})(I-T S_{B_b})^{-1}.
$$
The middle factor acts diagonally in the circular modes and has exactly the four zero orders $\pm1,\pm20$. Equality of the two disk multipliers is equivalent to a radial solution with the two Dirichlet zeros. The [crossing proof](two-prescribed-annulus.md) verifies that there are no other orders. The bracket against regular angular polynomials (finite sums of $\phi_n$) separates outgoing waves by the displayed Wronskian. Thus the symmetric complex bilinear form
$$
                              C(f,h)=[f,\mathcal D h]                \tag{5}
$$
has infinite rank even on the angular polynomials.

## 2. Removing dependencies among the measurements

Represent each measurement as integration of $F(-e,d_2)$ against a finite complex Borel measure of $e$ on the circle. Enlarge their span by the two point masses $\delta_{d_1},\delta_{d_2}$. Choose a basis consisting of these two and $\nu_1,\ldots,\nu_m$. For a measure $\nu$ write $B_\nu=\int B_e\,d\nu(e)$. A translation of **both** final obstacles by $y$ multiplies the pattern at $(-e,d_2)$ by $e^{i(d_2+e)\cdot y}$. The common scalar is harmless, so we can replace the measures in the unshifted calculation by $e^{ie\cdot y}\nu$.

We claim that after such a translation with $|y|<1$, the functionals
$$
                       h\longmapsto C(B_{\nu_i},h)                  \tag{6}
$$
are independent on angular polynomials, using the translated measures from now on. The translation bound is independent of the measurements.

To see this, consider the kernel on all measures at $Q$, before translation. Membership is equivalent to $\mathcal D B_\nu=0$ by symmetry and separation. The corresponding total field for the smaller disk vanishes at both circles. On the annulus it is a complex linear combination of $U_1,U_2,\bar U_1,\bar U_2$, where $U_i$ are the two physical totals there. This follows from the exact dimension four and (2) of the annular control theorem. The same representation holds throughout the smaller exterior by unique continuation for (1) of that theorem, since the coefficient is real.

At infinity each $U_i$ has incident measure $\delta_{d_i}$. Each $\bar U_i$ is the sum of the plane wave of direction $-d_i$, a regular wave with a smooth angular density $g_i$, and an outgoing wave. For detail, cut off the scattered field to zero inside a large ball while keeping it unchanged outside a larger ball. It is the outgoing convolution of its compact source $f_i$ with $\Phi$. Its conjugate is the outgoing convolution of $\bar f_i$ plus $(\bar\Phi-\Phi)*\bar f_i$. The latter is a plane wave integral since $\bar\Phi-\Phi=-iJ_0/2$. The densities $g_i$ are independent, by the independence of the two far fields proved in Section 4 of the annular control theorem and the formula for the far field as a constant times $\widehat f_i$ on the unit circle. Decomposition into an entire wave and an outgoing wave is unique by entire outgoing uniqueness. A measure giving the zero entire wave is zero by its circular Fourier coefficients. Hence the measure kernel is contained in
$$
    \operatorname{span}_{\mathbb C}
       \{\delta_{d_1},\delta_{d_2},
               \delta_{-d_1}+g_1\,d\omega,\delta_{-d_2}+g_2\,d\omega\},
                                                                    \tag{7}
$$
where $d\omega$ is normalized arclength. This argument also applies when the two negative directions are the two positive ones.

Let $H$ be the finite-dimensional space of densities of the absolutely continuous parts of measures in the enlarged measurement span that belong to $L^2$. In other words intersect the space of their $L^1$ densities with $L^2$. Along $y=t v$ for a fixed unit $v$, the orthogonal projections of $e^{-ie\cdot y}g_i(e)$ onto $H$ tend to zero as $t\to\infty$. For each matrix entry the amplitude is integrable, so this follows by splitting into monotone arcs of $e\mapsto e\cdot v$ and applying the Riemann-Lebesgue lemma. The Gram determinant of the two functions after subtracting these projections is real analytic in $t$, and is positive for large $t$. It is therefore nonzero for some $|t|<1$. At that choice, comparison of the absolutely continuous parts in (7) forces both density coefficients to be zero for a translated measurement in the kernel. The remaining two point masses preserve their span under translation. This proves (6).

There is a polynomial $h_*$ with
$$
 C(B_{\nu_i},h_*)=0,\quad C(h_*,h_*)=0,\quad \mathcal D h_*\ne0,    \tag{8}
$$
at which the $m+1$ scalar equations have independent differentials. Indeed the common kernel of (6) has finite codimension, so the restriction of (5) there still has infinite rank. Choose $u,v$ in it with $C(u,u)=C(v,v)=1$, $C(u,v)=0$, by polarization, scaling and successive orthogonal restriction. Take $h_*=u+i v$. The last derivative applied to $u$ is 2. Thus on a fixed finite-dimensional complex affine slice through $h_*$ we can use the $m+1$ left sides in (8) as coordinates $z$ on a small closed ball about zero in $\mathbb C^{m+1}$, by the inverse function theorem. Denote the corresponding polynomial by $h(z)$. Shrink the ball so $\|\mathcal D h(z)\|$ in outgoing Cauchy data is bounded below by a positive constant.

## 3. Replacing a compact family of potentials by disks

We give the approximation details since an approximation to one prescribed incident field alone would be insufficient. Let $q\ge0$ range in any compact family of continuous potentials supported on a common compact set outside $\overline B_{2L}$. Approximate them in one fixed bounded region away from $\overline B_L$ by disjoint sound-soft disks. We claim that, uniformly in $q$,
$$
          B^{\rm disks}_e\longrightarrow B^q_e
              \quad\text{in } X\text{ uniformly in }e,\qquad
          T^{\rm disks}\longrightarrow T^q
              \quad\text{in operator norm}.                        \tag{9}
$$
At each refinement the centers are fixed and the strictly positive radii depend continuously on $q$. The total perimeter tends to zero.

Cover the supports in the interiors of a fixed finite union $P$ of closed grid squares outside $\overline B_L$, with disjoint interiors. Subdivide into squares of side $\rho\to0$ and centers $x_i$. Use disk radii
$$
        t_i=\exp\left(-\frac{2\pi}{m_i}\right),\qquad
        m_i=\rho^2(q(x_i)+\rho).
$$
Thus $t_i\le\exp(-c_0/\rho^2)$ with a uniform $c_0>0$, even though the continuous potential can vanish at some grid points. In particular the required geometry and perimeter bound hold.

First consider the matrix
$$
    (M u)_i=\sum_{l\ne i}m_l\Phi(x_i-x_l)u_l .
$$
The inverses of $I+M$ are uniformly bounded in the maximum norm for all sufficiently fine meshes. Otherwise take vectors of maximum norm one with residual tending to zero and pass to $q\to q_*$ uniformly. Extend each vector by constants on the cells, calling the result $u_\rho$. At the centers $Mu$ differs from $\mathcal G((q+\rho)u_\rho)$ integrated over $P$ by $o(1)$ uniformly. The omitted cell has integral $O(\rho^2(1+|\log\rho|))$. For the other cells one uses the common modulus of continuity of $q$ and the kernel derivative bound $C(1+1/|x|)$ on bounded sets. Integrating the derivative bound over dyadic distance rings gives $O(\rho)$ for the kernel replacement, treating the finitely many nearest cells directly. The volume potentials of these bounded densities are equicontinuous by translation continuity of the locally integrable kernel. A uniformly convergent subsequence on $P$ therefore makes $u_\rho$ converge uniformly there to a continuous $u$ of norm one, using the residual and the mesh size. Then $u=-\mathcal G(q_* u)$ on $P$. The right hand side defines an outgoing homogeneous solution in the whole plane, impossible by real-potential uniqueness. This proves the inverse bound. The same consistency estimate gives convergence for right sides taken from compact families of continuous incidents on $P$, to the solutions of $u=f-\mathcal G(q u)$. These solutions depend continuously on $q,f$ by compactness of the integral operator, uniqueness and the Fredholm alternative.

For completeness compare the exact disk interactions with the matrix. Use on each disk the incident field space of regular solutions on $\overline B_{\rho/4}(x_i)$ with sup norm, and the product maximum norm. For data $f$ there, the outgoing correction by that one disk has expansion at distance $s\ge\rho/2$ in a fixed bounded range
$$
 S_i f(x)=-m_i\Phi(x-x_i) f(x_i)+
 O\left(\|f\|_\infty
      \left[m_i^2(1+|\log s|)+\frac{t_i^2}{\rho s}\right]\right).
                                                                    \tag{10}
$$
Indeed the order zero multiplier is $-J_0(t_i)/H_0^{(1)}(t_i)=-i m_i/4+O(m_i^2)$. For order of absolute value $n\ge1$, divide the data coefficient at radius $\rho/4$ by $J_n(\rho/4)$, then multiply by $-J_n(t_i)H_n^{(1)}(s)/H_n^{(1)}(t_i)$. The fixed-argument bounds from the [Bessel series](https://dlmf.nist.gov/10.8) give $C\|f\|_\infty(C' t_i^2/(\rho s))^n$. The bounds are uniform down to $s=\rho/2$, since $|H_n^{(1)}(s)|\le C(n-1)!(2/s)^n$ for $0<s\le\operatorname{diam}(P)+2L+1$, with the upper endpoint enlarged for any larger fixed observation set. Sum the geometric series. Summing the errors of (10) over the contributing disks costs $o(1)$ uniformly on other input disks and on $\overline B_L$.

Let $E$ take center values of the incident fields and let $J$ take a vector to the regular fields $\sum_{l\ne i}m_l\Phi(\cdot-x_l)u_l$ on the input disk at $x_i$. The logarithmic bound gives $\|J\|\le C$, and $EJ=M$. The inverse of $I+JE$ is $I-J(I+M)^{-1}E$. By (10) the exact equations for the individual incident fields are a norm $o(1)$ perturbation of this system. Indeed the input at each disk equals the external input plus all other scattered fields, so the leading monopoles move to the left with a plus sign. The solution gives the actual field by superposition, since the Dirichlet conditions hold and the corrections are outgoing. The inverse bound and the center convergence now give (9) by another Riemann sum on $\overline B_L$. The external inputs used for $T$ with unit Cauchy data are uniformly bounded and equicontinuous on a neighborhood of $P$ by Green representation. Thus their restrictions have compact closure, as do those of all plane waves. This justifies uniform operator convergence. At fixed mesh the disk series and the inverse give continuous dependence on the control parameters.

## 4. Enforcing the first pattern and the remaining scalar equations

In Section 5 of the [control theorem](positive-annular-control.md) take the changes of the two regular fields to be $0,h(z)$, respectively. For small $\delta>0$ these continuous nonnegative potentials depend continuously on $z$ and tend to $Q$ uniformly. Their supports lie in a common fixed compact set chosen before the measurements. Apply (9) for each $\delta$ with a single mesh for the whole ball of $z$, fine enough that the two errors in (9) are below $\delta^3$ and the perimeter below $\delta$. Denote the actual disk system by $A$. In the next formulas use a superscript $A$ for the new quantities and no superscript for the reference potential $Q$. By continuity of the volume equations and (9), $T^A\to T$ and $B^A_e\to B_e$ uniformly. More precisely (11) of the control theorem implies
$$
 \begin{aligned}
       B^A_{d_1}+T^A w_1^0-p_1^0&=O_X(\delta^3),\\
       H_2:=B^A_{d_2}+T^A w_{20}^0-p_{20}^0
                        &=\delta h(z)+O_X(\delta^3).              \tag{11}
 \end{aligned}
$$
Here $O_X$ means a bound in the sup norm of $X$ and all estimates are uniform on the control ball.

Use the first-wave maps $K(p),W(p),w(p)$ from [Section 2 of the finite receiver proof](two-prescribed-finite-receivers.md). They give an exact common outgoing wave for regular input $p$ close to $p_1^0$, are locally Lipschitz in $C^2$ wall and outgoing data norms and take the values $B_a,B_b,w_1^0$ at the center. By choosing the original $\|T\|$ sufficiently small, the equation
$$
                         p=B^A_{d_1}+T^A w(p)
$$
is a contraction near $p_1^0$. Its residual there is $O_X(\delta^3)$, so the fixed point satisfies $\|p-p_1^0\|_X=O(\delta^3)$, continuously in $z$. This gives *exact* equality of the first patterns and the walls differ in $C^2$ from their reference circles by $O(\delta^3)$. Their use in place of the circles in (3) changes the second pattern by $O(\delta^3)$ uniformly in the observation direction. Indeed the central solution operators are locally Lipschitz into the outgoing data norm by the combined layer integral equation on $C^2$ graphs. To obtain this estimate directly, in the pulled-back double layer the normal dot product with the chord and its change are bounded by $C|s-t|^2$ and $C\|\Delta X\|_{C^2}|s-t|^2$ by Taylor's formula. The squared chord denominator is comparable to $|s-t|^2$ with the corresponding relative Lipschitz bound. For the single layer the remaining bound is $C\|\Delta X\|_{C^2}(1+|\log|s-t||)$ using the logarithmic expansion. These integrable bounds give operator Lipschitz continuity, which passes to the bounded inverse and evaluation on the separated reporting circle. It passes also through the Neumann series in (2).

With the central circles held fixed, the operator $\mathcal D^A$ kills $p_{20}^0-T^A w_{20}^0$ exactly by (2) and the common outgoing correction for the unperturbed circular input. Consequently
$$
 \mathcal D^A B^A_{d_2}=\mathcal D^A H_2,\qquad
 [B^A_{d_2},\mathcal D^A B^A_{d_2}]=[H_2,\mathcal D^A H_2].
$$
The second identity uses symmetry. Thus for the **actual moving central walls**, (3) and (11) give
$$
 \begin{aligned}
  \frac{4i}{\kappa\delta}\int F(-e,d_2)\,d\nu_i(e)
                       &= C(B_{\nu_i},h(z))+o(1),\\
  \frac{4i}{\kappa\delta^2}F(-d_2,d_2)
                       &= C(h(z),h(z))+o(1).                      \tag{12}
 \end{aligned}
$$
At $e=d_1$ the entry is already zero by reciprocity and the first match. All right sides in (12) together are $z+o(1)$ uniformly and continuously. The negative error maps the fixed closed ball into itself for small $\delta$. Brouwer's theorem gives a zero of the left sides. Translate by the vector chosen in Section 2, restoring all original measurements, including any linear combinations of the two special point masses.

The second pattern is $O(\delta)$ in sup norm by (3) and (11). It is nonzero since the difference of the outgoing contributions of the central pieces divided by $\delta$ tends uniformly in the controls to $\mathcal D h(z)$, bounded away from zero. If the far field vanished, Rellich uniqueness and connectedness outside the central larger piece and the disks would make that outgoing difference plus its regular return vanish on the reporting annulus. The outgoing part would extend to an entire outgoing solution and hence be zero. This proves the strict inequality.

Finally the regular inputs at the smaller central obstacle converge to $p_1^0,p_{20}^0$ by (11) and (2), and the outgoing parts to $w_1^0,w_{20}^0$. On a fixed closed subannulus strictly between $a,b$ the total fields therefore converge to the independent circular fields from the control theorem, by the same separated layer evaluation. Translation and the constant incident phase factors preserve the Gram eigenvalues. Shrinking $\delta$ if necessary gives half the limiting least eigenvalue and half the limiting area difference as uniform lower bounds. A ball containing the fixed mesh region and central disks, enlarged by two for discretization and translation, works for every choice of measurements and $\epsilon$.

**What worked.** Two exact patterns in the auxiliary medium give a fixed bounded region where very small disks can act. The three-order accuracy of the regular input lets the moving walls restore the first pattern without affecting the leading quadratic equation at the reversed second direction. The measure argument makes the enclosing radius independent even of the chosen linear functionals.

**Where this stops.** The number of common disks can grow without bound. Their perimeter goes to zero but their scattering need not vanish. In the limit the continuous potential remains in the field equation. Thus the limit is not an admissible homogeneous two-wave counterexample. No positive lower bound for the second-pattern error can follow from the enclosing radius, central area difference, the two directions and a perimeter bound alone.

[Checks](check_fixed_ball.py) test the small disk coefficient, the symmetric feedback identity, the independent measurement equations and the quadratic normalization.
