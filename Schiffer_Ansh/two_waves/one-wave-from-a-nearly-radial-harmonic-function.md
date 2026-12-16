# One wave from a test with one harmonic function in any dimension

Scale lengths by the wavenumber. The equation in the fluid is $(\Delta+1)U=0$. The obstacles are bounded closed sound-soft solids with $C^2$ boundary and connected exterior in $\mathbb R^n$, $n\ge2$. The data are the whole complex far field for a prescribed incident plane wave.

Fix $0<a<R_0<R$ and $0<c_0\le1$. Write $B_r$ for a ball of radius $r$ about the origin and $S_r=\partial B_r$. For $D\subset B_{R_0}$ let $h_D$ be harmonic in $B_R\setminus D$, zero on $D$ and one on $S_R$. For $c\in[c_0,1]$ put
$$
 h_c(x)=c+(1-c)\frac{\int_a^{\max(a,|x|)}s^{1-n}\,ds}
                                  {\int_a^R s^{1-n}\,ds}
                        \qquad(x\in B_R).                         \tag{1}
$$

**Theorem.** There is an $\varepsilon>0$, depending only on the displayed geometric parameters, $c_0$ and $n$, such that
$$
                   \min_{c_0\le c\le1}
           \|h_D-h_c\|_{L^2(B_R)}<\varepsilon                    \tag{2}
$$
implies that **any one prescribed incident direction identifies $D$** against all admissible competitors. Neither the bound $R_0$ nor the test (2) is imposed on a competitor.

The center can be translated. There is no upper frequency threshold on the scaled radius $a$. Section 4 gives examples with arbitrarily many particles, as well as connected examples. The argument uses the positive lower bound $c_0$. It gives no numerical value of $\varepsilon$.

## 1. The limiting equation

Suppose (2) holds along a sequence $D_j$ with the error tending to zero. Pass to limits $c_j\to c$ and $d_j\to d$ of the constants and unit incident directions. Write $h_j=h_{D_j}$. Then $h_j\to h_c$ strongly in $L^2(B_R)$, weakly in $H^1(B_R)$ by the minimizing property and comparison with a fixed cutoff vanishing in $B_{R_0}$. Also $|D_j|\to0$ since $h_c\ge c_0$.

Let $U_j$ be the total field extended by zero into the solid. Allow scalar multiples of the fields for now, with incident parts $A_j e^{i x\cdot d_j}$, $A_j\to A$. Given local weak $H^1$ and strong $L^2$ convergence to $U$, subtract the harmonic identity tested with $U_j\varphi$ from the field identity tested with $h_j\varphi$. For smooth $\varphi$ supported in $B_R$ this gives
$$
       \int \big((h_j\nabla U_j-U_j\nabla h_j)\cdot\nabla\varphi
                          -h_jU_j\varphi\big)=0 .
$$
The two products with gradients pass to the limit by weak and strong convergence. Since $h_c$ is positive and Lipschitz, the limit identity holds for $\varphi=f/h_c$ with $f$ smooth and compactly supported there. Using
$$
     \Delta h_c=\beta c\,dS_a,\qquad
     \beta=\frac{(1-c)a^{1-n}}{c\int_a^R s^{1-n}\,ds}\ge0 ,
$$
where $dS_a$ is surface measure, gives
$$
       \int_{\mathbb R^n}(\nabla U\cdot\nabla f-Uf)
                         +\beta\int_{S_a}Uf\,dS_a=0 .             \tag{3}
$$
Indeed the cross terms amount to $-\int\nabla h_c\cdot\nabla(U\varphi)$. The equation is free outside $\overline B_{R_0}$ by ordinary local convergence, so (3) extends to all compactly supported tests. The remainder after subtracting $A e^{i x\cdot d}$ is outgoing by the exterior representation on a fixed sphere in the free region.

For $A=0$ the imaginary part of Green's identity on a large ball gives zero outgoing flux since $\beta$ is real. Rellich's lemma gives zero outside $S_a$, and then the trace term in (3) vanishes. The field is free throughout space, hence zero. This gives uniqueness even at interior Dirichlet eigenvalues.

For $A_j=1$ the required compactness always holds after extraction. Otherwise divide by a diverging $H^1(B_{R+1})$ norm. Interior estimates on a free annulus about $S_R$ and exterior representation give bounds on every larger fixed ball. The normalized fields therefore have a limit as above with $A=0$, necessarily zero. They tend strongly to zero in $L^2$ on larger balls. Testing their equations with their complex conjugates times a cutoff squared gives
$$
        \int_{B_{R+1}}|\nabla U_j|^2
             \le C\int_{B_{R+2}}|U_j|^2
$$
for these normalized fields, contradicting normalization. Thus one can extract the stated limit for the original fields with $A=1$. The same exterior representation gives $|U_j-e^{i x\cdot d_j}|\le C|x|^{-(n-1)/2}$ uniformly for $|x|>2R+2$.

## 2. The limiting field has no separating set of zeros

Take $A=1$. The field is invariant under every orthogonal transformation fixing $d$. In each plane spanned by $d$ and a unit $v\perp d$ we will show that off $S_a$ its zeros are locally finite. In particular the complement of its zeros is connected separately inside and outside the sphere. In fact any two nonzero points in the same region can be joined to the same nonzero point of the positive incidence axis in their respective planes. Such axis points exist by the argument below.

Write $\nu=(n-2)/2$ and, within a degree $l$, write $J=J_{l+\nu}$ and $H=H^{(1)}_{l+\nu}$. In an orthonormal spherical harmonic basis $Y_{lm}$ the plane wave has radial factors $r^{-\nu}J(r)$ with coefficients $(2\pi)^{n/2}i^l\overline{Y_{lm}(d)}$. Retaining these coefficients, the radial factors for (3) are
$$
 \begin{cases}
     r^{-\nu} A_l J(r), & r<a,\\
     r^{-\nu}\big(J(r)+B_l H(r)\big),& r>a,
 \end{cases}
 \quad
 \begin{aligned}
 \lambda_l&=\tfrac{i\pi a}{2}J(a)H(a),\\
 A_l&=(1+\beta\lambda_l)^{-1},\\
 B_l&=-\tfrac{i\pi a\beta}{2} A_l J(a)^2 .
 \end{aligned}                                                    \tag{4}
$$
Indeed the trace is continuous and the exterior radial derivative minus the interior one is $\beta$ times the trace. The [Wronskian](https://dlmf.nist.gov/10.5.E3) $JH'-J'H=2i/(\pi r)$ gives exactly these relations, with no division by $J(a)$. If $\beta>0$ and $J(a)\ne0$, the denominator has strictly positive imaginary part. In every other case it is one. By [fixed-argument large-order asymptotics](https://dlmf.nist.gov/10.19.i),
$$
        \lambda_l=O((1+l)^{-1}),\qquad
        |B_l|\le C^{l+1}/(l!)^2 .                                 \tag{5}
$$
These expansions follow mode by mode from regularity at the origin and radiation at infinity. They converge smoothly on compact radial intervals of each side up to the sphere by the same estimates and the Bessel recurrences, with the origin treated by regularity. The trace on $S_a$ is nonzero in every sufficiently large degree, since $J(a)\ne0$ there and the sum of $|Y_{lm}(d)|^2$ over $m$ equals the positive dimension of the degree divided by the area of the unit sphere.

**Outside.** The [angular continuation argument](../scratchpad/angular-decay-all-dimensions.md#experiment-1-descend-the-angular-estimates-to-one-complex-plane) applies directly to the exterior series by (5), including the polynomial growth of the plane coefficients. Here we use only its conclusion on the zero set of a field. To recall the reasoning, in complex variables $\ell=\log r$ and $b=\omega\cdot d$ the outgoing and conjugate incoming fields on a meridian are entire, with the angular polynomials of degree $l$ bounded by $C^{l+1}(1+|b|)^l$. In the present invariant case both sheets give the same polynomial. On the strip $x=\Re\ell$ large and $|\Im\ell|<\pi/4$, after division by $e^{\pm ir}$ the two expressions are
$$
          e^{\pm ir(b-1)}+e^{-(n-1)\ell/2} Q_\pm,\qquad
                         |Q_\pm|\le C e^{C(1+|b|)} .
$$
The [angular trace proof, Experiments 2 and 3](../scratchpad/soft-disk-angular-fibers.md) consequently forces $\ell$ constant on each common analytic curve. In brief, the trace of $(r(b-1))^{-2}$ on any nonconstant component has exponentially small argument on this strip and decays exponentially. The gradient bound for the imaginary part of its logarithm contradicts decay unless the fibers there are empty. Higher even traces then propagate emptiness. These steps use only the displayed strip bounds and finite exponential type in $b$ on compact sets of $\ell$.

A real accumulation away from the axis would give a common analytic curve by local finiteness of zero-dimensional analytic sets. The same holds on the axis since the real angular parametrization has only finite fibers locally, including $b=\pm1$. Constancy of radius would give a whole circle of zeros by analytic continuation in angle, hence a whole sphere by invariance. At any fixed $r>a$ this is impossible since
$$
             \left|\frac{B_l H(r)}{J(r)}\right|
                 =O_r\big((a/r)^{2l}/(1+l)\big)
                       \quad(l\to\infty) .
$$
This proves the exterior assertion.

**Inside.** There is a function $g\in L^1(S_1)$ such that for $|x|<a$
$$
              U(x)=e^{ix\cdot d}
                       +\int_{S_1}e^{ix\cdot\theta}g(\theta)\,dS_1(\theta).
                                                                    \tag{6}
$$
To see this let $S$ act on measures on the unit sphere by the kernel
$a^{n-1}\Phi(a\omega-a\theta)$, where $(-\Delta-1)\Phi=\delta_0$ and $\Phi$ is outgoing. This maps finite measures to integrable functions by the integrable singularity $O(|\omega-\theta|^{2-n})$ for $n>2$, logarithmic for $n=2$. It acts in each degree by $\lambda_l$. Indeed the single layer with density $Y_{lm}$ on $S_a$ has continuous value, derivative jump $-Y_{lm}$ and outgoing exterior. The same Wronskian calculation as in (4) gives the trace $\lambda_l Y_{lm}$. Fubini gives the corresponding coefficients for measures.

Choose $2p>n-1$ with $p$ integral and use
$$
         A_l-1=\sum_{j=1}^{p-1}(-\beta\lambda_l)^j
                                 +(-\beta\lambda_l)^p A_l .
$$
Applied to the coefficients of the unit mass at $d$, the finite sum is the integrable density $\sum_{j=1}^{p-1}(-\beta)^j S^j\delta_d$. The remainder is square integrable, since its squared coefficient sum is bounded by $C\sum_l(1+l)^{n-2-2p}$. This proves (6) without a smallness requirement on $\beta$.

In a meridian put $x=sv+td$ and continue (6) to complex $s,t$. Call the resulting entire function $F$ and let $F^\#(s,t)=\overline{F(\bar s,\bar t)}$. For real $s$ the common zeros lie in a fixed compact rectangle in the $t$ plane and have bounded $s$. In fact as $\Im t\to-\infty$ divide $F$ by $e^{it}$ and use dominated convergence, since the density has no atom at $d$. For $\Im t\to+\infty$ use $F^\#$. This is uniform in $s,\Re t$. In the remaining strip the integrals tend uniformly to zero as $|s|+|\Re t|\to\infty$ by approximation by smooth densities and decay of their spherical Fourier transforms. The weights from $\Im t$ run over a compact family in $L^1$.

The common zeros for real $s$ thus project to a finite set of $s$. Indeed each fiber is finite by the bound just proved and holomorphicity in $t$. Near any real $s_0$ enclose its common zeros by small disks with $F$ nonzero on the circles. All nearby common zeros for real $s$ stay in these disks by compactness. In each disk the product of $F^\#$ over the roots of $F$ counted with multiplicity is holomorphic in $s$, by Weierstrass preparation or the [contour argument](plane-waves-plus-regular-densities.md#1-projection-along-a-plane-wave). Thus any accumulation of projected values makes the projection contain a neighborhood of that value. Its interior would then be both open and closed in $\mathbb R$, impossible by boundedness. This proves the interior assertion, also at the origin.

## 3. Comparison with any other obstacle

Suppose distinct obstacles $E_j$ produce the same data as $D_j$. Denote the unbounded common exterior by $G_j$. The fields agree there by Rellich's lemma and unique continuation. All $E_j$ lie in one fixed ball. Otherwise at a farthest point of $E_j$ outside a large ball the outward ray lies in $G_j$, so $U_j$ vanishes there by continuity. This contradicts the uniform far estimate in Section 1.

If $E_j\subset D_j$, any component of $\operatorname{int}D_j\setminus E_j$ carries a nontrivial Dirichlet eigenfunction of eigenvalue one by restriction of the field for $E_j$. Indeed it vanishes on $\partial D_j$ from the common exterior, and it cannot vanish on any open part of the connected exterior of $E_j$. There is a nonempty component since the solids are distinct and closures of their interiors. The restriction belongs to $H^1_0$ by truncating real and imaginary parts away from zero, using continuity and zero boundary values. Faber–Krahn would give a fixed positive lower bound on $|D_j|$, impossible for large $j$.

Otherwise take a component $\Omega_j$ of $(\mathbb R^n\setminus D_j)\setminus\overline G_j$ containing a point of $\operatorname{int}E_j$ outside $D_j$. On its boundary $U_j$ vanishes by its own condition or equality from $G_j$. As above $U_j|_{\Omega_j}$ is a nontrivial Dirichlet eigenfunction, so $|\Omega_j|\ge v_n>0$. Its extension $W_j$ by zero is bounded in $H^1$ with support in a fixed ball. Pass to weak $H^1$, strong $L^2$ and almost everywhere limits $W$, also taking $U_j\to U$ almost everywhere. Then $W\ne0$. Indeed $U\ne0$ almost everywhere by analyticity and nontriviality on both sides of the sphere, so $W=0$ would imply $\mathbf1_{\Omega_j}\to0$ almost everywhere, contradicting the volume bound.

Off $S_a$ wherever $U\ne0$, the quotient $W/U$ is locally $H^1$ and equals zero or one almost everywhere. Its gradient vanishes by differentiating its square. By Section 2 it is constant on each side after deleting the zeros. It is zero on the outer side by compact support. On the inner side the value one is impossible since $W$ has matching traces and $U$ has nonzero trace on $S_a$. This contradicts $W\ne0$ and proves the theorem.

## 4. Examples at every fixed finite strength

Fix $a>0$ and $0<\beta<\infty$. For small $\eta>0$ take a maximal $\eta$-separated set of centers $x_i$ on $S_a$ in Euclidean distance, and let $P_i$ be their nearest-center patches on $S_a$, splitting ties measurably. Each patch is contained in $B_\eta(x_i)$ up to its boundary and has area comparable with $\eta^{n-1}$ since it contains the cap of radius $\eta/2$. Let $b=\eta/4$ and put a closed ball of radius $\rho_i$ at each $x_i$, with
$$
 \int_{\rho_i}^{b}s^{1-n}\,ds=\frac{|S_1|}{\beta |P_i|}.             \tag{7}
$$
For example $\rho_i=b\exp(-2\pi/(\beta |P_i|))$ in the plane and $\rho_i=(1/b+4\pi/(\beta |P_i|))^{-1}$ in three dimensions. For every sufficiently small $\eta$ the union is identified by any one plane wave. The total energy of the radial transitions from zero to one on the individual annuli is exactly $\beta |S_a|$.

Here is the verification of (2). Let $\psi_\eta$ equal these harmonic transitions in the annuli, zero on the balls and one outside the cells of radius $b$. The cells have total volume $O(\eta)$, so $\psi_\eta\to1$ in $L^2(B_R)$ and weakly in $H^1(B_R)$ by the energy bound. For any $f\in H^1(B_R)$ zero on the balls, Green's formula and (7) give
$$
  \int\nabla\psi_\eta\cdot\nabla f
      =\beta\sum_i |P_i|\,\operatorname{avg}_{\partial B_b(x_i)} f .
$$
The right side differs from $\beta\int_{S_a} f$ by at most $C\sqrt\eta\|\nabla f\|_2$. Indeed subtract the mean on $B_{2\eta}(x_i)$ in both surface averages. The scaled trace and Poincaré inequalities bound their difference by
$C\eta^{1-n/2}\|\nabla f\|_{L^2(B_{2\eta}(x_i))}$. The constants are uniform since the rescaled caps are smooth graphs of bounded slope. Multiply by $|P_i|$, sum by Cauchy–Schwarz and use bounded overlap.

For the union $D$ take a subsequential weak $H^1$ and strong $L^2$ limit $h$ of $h_D$ as $\eta\to0$. Test the harmonic equation by $\psi_\eta\varphi$ and the last identity by $h_D\varphi$ for smooth compactly supported $\varphi$. Subtraction gives
$$
 \int(\psi_\eta\nabla h_D-h_D\nabla\psi_\eta)\cdot\nabla\varphi
       +\beta\int_{S_a}h_D\varphi=o(1).
$$
Consequently $\int\nabla h\cdot\nabla\varphi+\beta\int_{S_a}h\varphi=0$, with $h=1$ on $S_R$. By uniqueness this is (1) with
$$
                  c=\big(1+\beta a^{n-1}\int_a^R s^{1-n}\,ds\big)^{-1}>0.
$$
All subsequences have the same limit and the theorem applies, taking for instance $c_0=c/2$.

In $n\ge3$ one can also join the balls by arbitrarily thin smooth tubes. For each fixed configuration use a tree of disjoint smooth arcs except at their attachments, avoiding the other balls and staying inside $B_{R_0}$. Smooth regular neighborhoods joining the balls can be taken to contain the balls, have connected exterior and lie in the union of the balls and a shrinking neighborhood of the arcs, with the ends continued a short way into the balls. For example, attach one new ball at a time by a tube, rounding the circular junctions outwards. Each joining step preserves the topology of a ball.

For fixed configuration the arcs admit cutoffs equal to one on shrinking tubes and tending to zero in $H^1$. Use one up to distance $t^2$, zero beyond distance $t$, linear in log distance between. The $s$-neighborhood of the fixed arcs has volume $O(s^{n-1})$, so summing the squared gradient on dyadic distance ranges gives $O(1/|\log t|)$ even for $n=3$. Choose the tubes and rounded ends within the inner neighborhoods where they add material. Multiplying $h_D$ by one minus this cutoff gives admissible functions for the enlarged solids tending to $h_D$ in $H^1$ by boundedness of $h_D$ and absolute continuity of its gradient integral. Minimization and the Dirichlet energy identity for the difference from $h_D$ then give strong $H^1$ convergence of the new harmonic functions. Thus (2) persists if the connections are sufficiently thin for each fixed configuration.

**What worked.** Subtracting the harmonic equation transfers just the one scalar test (2) to the scattering equation. The exterior coefficient estimate and the interior integral (6) rule out separating zeros on opposite sides. A nonzero trace ties the two sides together.

**What this does not cover.** The proof gives no uniform tolerance as $c_0$ tends to zero. If the limiting auxiliary function vanishes in the whole inner ball, division in Section 1 fails there. Near a general positive nonradial function the limiting scattering equation can still be derived, but Section 2 depends on the spherical layer. The [checks](check_spherical_layer.py) test (4), including zeros of $J(a)$, the multiplier expansion and (7). They do not prove the compactness assertion or quantify its tolerance.
