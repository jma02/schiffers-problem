# Two measured patterns, their reflected conjugates and entire fields

Fix $k>0$ and two distinct incident directions $a,b$ in $\mathbb R^N$, $N\ge2$. Opposite directions are allowed. Let $D$ be a nonempty bounded sound-soft obstacle with $C^2$ boundary and connected exterior. Use the normalization
$$
       U_d=e_d+w_d,\qquad e_d(x)=e^{ikd\cdot x},\qquad
       w_d(r\theta)=r^{-(N-1)/2}e^{ikr}\big(F_d(\theta)+O(r^{-1})\big).
$$
Write $JF(\theta)=\overline{F(-\theta)}$. From the two measurements alone form
$$
                 R=\dim_{\mathbb C}\operatorname{span}
                            \{F_a,F_b,JF_a,JF_b\}.                  \tag{1}
$$

**Theorem 1.** Always $R=3$ or $4$. If $R=3$, the patterns determine a nonzero real entire Helmholtz solution $f$, unique up to a real factor among entire extensions of real combinations of the measured total fields. It vanishes on **every** obstacle boundary giving these measurements. In particular every material component of every such obstacle has $k^2$ as a Dirichlet eigenvalue.

If even one of these boundaries contains a nonempty relatively open patch on which a nonzero polynomial vanishes, then $R=4$. This includes a flat patch and, for example, a small piece of a sphere, quadric or torus. In the plane $R=3$ also forces the entire boundary of every candidate to be real analytic.

**Theorem 2.** Suppose $D_1\ne D_2$ give the same two patterns. Let $G$ be the unbounded common exterior and $C$ any nonempty connected component of $E_i\setminus\overline G$, where $E_i=\mathbb R^N\setminus\overline{D_i}$. Let $h$ be the real Dirichlet multiplicity of $k^2$ on $C$. Let $t$ be the dimension of the subspace of the eigenspace consisting of restrictions of real entire Helmholtz solutions. Let $t_0$ count those extending to entire solutions tending to zero at infinity. Then
$$
           4-R\le t,\qquad h\ge R+t,\qquad h\ge 4+t_0.             \tag{2}
$$
Thus at $h=4$ there is **no** nonzero decaying entire eigenfunction. There is precisely one independent entire eigenfunction if $R=3$ and none if $R=4$. A pair with $h=4$ and even one entire eigenfunction cannot match at two directions if either obstacle has an algebraic patch anywhere, including on an auxiliary component far from $C$.

Here the test of $R$ uses only the original two columns. Neither their reflected conjugates nor any wave generated below requires measuring a third incident field. The [operator rank obstruction](operator-rank-for-prescribed-matches.md) concerns a different operator and uses the candidate obstacles.

## 1. Computing the entire field and the multiplicities

Use the constants and angular integral
$$
 c_k=(k/(2\pi))^{(N-1)/2}e^{i\pi(N-1)/4},\qquad
 H_v(x)=\int_{S^{N-1}}e_\theta(x)v(\theta)\,dS(\theta).
$$
For $p=Ae_a+Be_b$, put $w=Aw_a+Bw_b$ and $v=c_k(AF_a+BF_b)$. We claim
$$
   2\Re(p+w)\text{ extends to an entire solution}
            \quad\Longleftrightarrow\quad Jv=v.
                                                                    \tag{3}
$$
In that case the extension is
$$
                            f=p+\bar p+H_v .                       \tag{4}
$$

Indeed $H_v$ has outgoing coefficient $c_k^{-1}v$ and incoming coefficient $\bar c_k^{-1}v(-\theta)$, as in [Section 3 of the plane-wave proof](plane-waves-plus-regular-densities.md). The outgoing and incoming coefficients of $w+\bar w$ are $c_k^{-1}v$ and $\bar c_k^{-1}\overline{v(\theta)}$. Thus $w+\bar w-H_v$ has zero outgoing coefficient. If $w+\bar w$ extends to an entire solution, the difference is an entire incoming solution and hence zero. Conversely when $Jv=v$ the difference has both coefficients zero, so vanishes in the exterior by Rellich's lemma. This proves (3) and (4), including uniqueness by continuation.

The two patterns $F_a,F_b$ are independent. Otherwise a nonzero $p$ would vanish on the entire boundary by Rellich's lemma. After division by $e_a$ the result is constant on every line perpendicular to $a-b$, hence zero throughout $D$ by following such lines to their endpoints, a contradiction. Also the four real and imaginary parts of the total fields are independent on any exterior open set. A real relation gives $\Re(p+w)=0$ throughout the exterior. At infinity $p+\bar p$ tends to zero, hence is zero by mean square averaging over expanding balls. Now $w$ is purely imaginary and outgoing and so is also incoming and zero. Independence of $F_a,F_b$ finishes the argument.

Let $T=\operatorname{span}_{\mathbb C}\{F_a,F_b\}$. The $J$-fixed part of $T$ has real dimension $4-R$, since $T\cap JT$ has that complex dimension and is invariant under $J$. In fact any member of this intersection is a fixed vector plus $i$ times another fixed vector. Solve $Jv=v$ as a real linear system for $\Re A,\Im A,\Re B,\Im B$. By (3) its solution space has real dimension $4-R$ and (4) gives the same field for all candidates.

On this solution space the map to the atomic coefficients of $p+\bar p$ is injective. To see this, suppose $p+\bar p=0$. Then $H_v$ vanishes on $\partial D$ by (4), so $F_D v=0$ for the far-field operator of $D$ acting on densities. But $v=c_k F_D(A\delta_a+B\delta_b)$. By normality $F_D^*v=0$, and pairing with the input measure gives $\|v\|_2^2=0$. The adjoint output is continuous, so this pairing is valid. The normalization and proof of normality are given [here](plane-waves-plus-regular-densities.md). This also handles a purely imaginary standing wave for opposite incidences.

For nonopposite directions the lines $\mathbb R a,\mathbb R b$ are independent. For opposites there is just one line. The [cancellation theorem on independent lines](cancellation-on-independent-lines.md) bounds the complex dimension of the possible atomic vectors in (4) by one, since $v$ is real analytic on the sphere. The vectors used here are fixed under conjugation and exchange of opposite orientations, so their real dimension is at most one too. This proves $4-R\le1$. The nonzero field for $R=3$ cannot vanish identically on any material component, by unique continuation. This gives the asserted interior eigenvalues.

To prove (2), take the span $V$ of the four real fields on $C$. They are in the Dirichlet eigenspace by the [restriction argument](how-fast-two-matching-directions-separate.md), and $\dim V=4$. The intersection with the space counted by $t$ has dimension $4-R$ by (3). Indeed an extension from $C$ agrees throughout the native exterior by connectedness, and conversely (4) gives such an extension. Its intersection with the space counted by $t_0$ is zero. Decay in (4) forces $p+\bar p=0$ by averaging, and the preceding injectivity argument applies. Adding dimensions gives (2). Notice that the entire eigenfunctions counted by $t$ are not assumed to have any growth bound.

## 2. Algebraic patches of entire zero sets

The remaining assertion uses a fact about plane waves that does not involve obstacles or the number of measurements.

**Lemma.** Let
$$
             u=\sum_{j=1}^M c_j e_{d_j}+H_g,\qquad M\ge1 ,          \tag{5}
$$
where the $d_j$ are distinct real unit vectors, the $c_j$ are nonzero and $g$ is smooth on the sphere. The field may be complex. If $u$ vanishes on the entire $C^2$ boundary of a bounded nonempty open solid, no nonzero polynomial vanishes on any open patch of that boundary.

**Step 1. A plane section.** Fix $d=d_1$, a real unit vector $e\perp d$ and a point $x_0$. Require the pairs
$$
              (\alpha_j,\beta_j)=(d_j\cdot e,d_j\cdot d)
$$
to be distinct. This holds for a dense set of $e$ since only pairs having equal $\beta_j$ need be separated. In the plane it holds for either choice. Write $x=x_0+se+zd$.

Suppose that $u$ vanishes along a real open arc $z=z(s)$ of an algebraic graph in this plane. We prove that the arc must be straight. We may shrink the arc and use an irreducible polynomial relation $P(s,z)=0$ of positive degree in $z$, with simple roots away from finitely many exceptional values of $s$. Indeed factor over $\mathbb C$, discard vertical factors and avoid zeros of leading coefficients, discriminants and pairwise resultants. Then the graph follows one analytic root. Both $u$ and $u^\#(x)=\overline{u(\bar x)}$, as entire functions of complex coordinates, vanish there. Their identities continue with this root to large $s$ along any path avoiding the finitely many exceptions.

At **real** $s$, every common zero in $z$ satisfies $|\Im z|\le C$. For $\Im z=-T$ divide by $e^{kT}$ in (5). The absolute value of the first plane term after division is $|c_1|$, the others tend uniformly to zero since $\beta_j<1$ for $j\ne1$, and the density contribution is at most
$$
              \int |g(\theta)|e^{-kT(1-\theta\cdot d)}\,dS(\theta)
                                     \longrightarrow0.
$$
Use $u^\#$ for $\Im z=+T$.

To describe the continued branch near infinity take $s=w^m$ where $m$ is the order of the permutation of the roots around infinity. Then $z(w)$ is single-valued holomorphic outside a disk. The polynomial root bound gives at most polynomial growth there, since the ratios of coefficients to the leading coefficient are rational functions of $s$. Hence there is a convergent Laurent expansion with finitely many positive powers. On the ray $w>0$ the boundedness of $\Im z$ makes all positive-power coefficients real. On the ray $\arg w=\pi/m$ it forces each positive exponent with nonzero coefficient to be divisible by $m$. Indeed along that ray $s$ is real negative and the coefficient of $|w|^l$ has been multiplied by $e^{i\pi l/m}$. Thus on the positive real tail
$$
       z(s)=P_0(s)+z_0+\eta(s^{-1/m}),\qquad \eta(0)=0,              \tag{6}
$$
where $P_0$ is a real polynomial with zero constant term, $z_0$ is complex and $\eta$ is holomorphic near zero.

The term $H_g(x)$ in (5) tends to zero on this tail. The real displacement tends to infinity and the imaginary displacement stays bounded, so the uniform decay argument in [Section 1 here](plane-waves-plus-regular-densities.md) applies. If $\deg P_0\ge2$ the plane terms up to $o(1)$ are a sum of nonzero multiples of
$$
               \exp\big(ik(\alpha_j s+\beta_j P_0(s))\big).
$$
Differences of the phase polynomials are nonconstant by the choice of $e$. The sum cannot tend to zero. Its limiting mean square on $[S,2S]$ as $S\to\infty$ is the sum of squared moduli of the coefficients. The cross averages tend to zero by integration by parts using the eventually monotone derivative of each phase difference, bounded away from zero.

**Step 2. A line at infinity.** We are left with $P_0(s)=\lambda s$ for $\lambda$ real, allowing zero. Put $v=e+\lambda d$ and group the terms by $\tau_j=d_j\cdot v$. Set
$$
      B_\tau(y)=\sum_{\tau_j=\tau}
          c_j e^{ikd_j\cdot(x_0+z_0d)}e^{ik\beta_j\eta(y)}.
$$
The vanishing identity reads
$$
         \sum_\tau e^{ik\tau s} B_\tau(s^{-1/m})
                       +H_g(x_0+sv+(z_0+\eta(s^{-1/m}))d)=0.         \tag{7}
$$
By mean square averaging $B_\tau(0)=0$ for every $\tau$. Neither $|v|$ nor $-|v|$ occurs among the $\tau$, since such a group would have just one direction and a nonzero coefficient.

If $\eta$ is nonconstant, every $B_\tau$ is nonzero as a holomorphic function. Within each group the $\beta_j$ are distinct by the choice of the plane. Distinct exponentials are independent, and the range of $\eta$ contains an open set. Thus among the $B_\tau$ there is a finite smallest vanishing order $l\ge1$. The first term in (7) is
$$
                s^{-l/m}\left(\sum_\tau b_\tau e^{ik\tau s}+o(1)\right)
$$
with at least one $b_\tau\ne0$.

To this same accuracy the second term in (7) involves only frequencies $\pm k|v|$. In detail, first expand the factor $e^{ik\theta\cdot d\,\eta(y)}$ in powers of $y=s^{-1/m}$ through degree $l$, with uniform error $O(s^{-(l+1)/m})$. Each remaining integral has a fixed smooth density, including the fixed exponential at $x_0+z_0d$. Slice the sphere by $\theta\cdot v/|v|$. The endpoint expansion in [Section 2 of the plane-wave proof](plane-waves-plus-regular-densities.md) to any fixed order gives terms with factors
$$
                       e^{\pm ik|v|s}s^{-(N-1)/2-j},
                                    \qquad j=0,1,\ldots .
$$
Only a finite Taylor expansion is needed here. In the endpoint coordinates the angular integral is smooth in squared transverse radius by averaging out odd powers. With a smooth cutoff near each endpoint subtract enough powers times the inward exponential to make the remainder integrable after any prescribed finite number of integrations by parts, as in the linked proof. The interior is estimated directly by parts. Thus after multiplication by the powers of $s^{-1/m}$ only finitely many exponents at most $l/m$ need be retained, with an $o(s^{-l/m})$ remainder.

In (7) collect equal frequencies at each order. At the smallest order with nonzero coefficients, multiply by the corresponding power of $s$ and average the squared modulus. This gives a contradiction since a nonzero trigonometric sum cannot tend to zero. Such an order exists since no endpoint frequency can cancel any $b_\tau$ at order $l/m$. Hence $\eta=0$. The affine identity in (6) continues back along the original path to the real arc, proving the assertion about the plane section.

**Step 3. From sections to the wall.** Suppose an open wall patch is contained in the zero set of a nonzero polynomial. Somewhere on this patch the normal has nonzero dot product with $d$. Otherwise the constant vector field $d$ is tangent throughout the patch, so a line segment parallel to $d$ is in the patch. Analyticity extends the zero along the full line. This is impossible by averaging (5) against the conjugate of the first plane term along the line, using $\beta_1=1>\beta_j$ for $j\ne1$ and decay of $H_g$.

Graph a smaller patch over a ball in $d^\perp$ with height along $d$. For each base point in the ball, a dense set of lines through it satisfies the condition of Step 1 and gives a plane on which the polynomial is not identically zero. Indeed a polynomial vanishing on an open family of these planes would vanish on an open set in space. On each line the height is affine away from finitely many exceptional parameters by Steps 1 and 2. Its second derivative along the line vanishes everywhere by continuity. The Hessian vanishes by density, so the patch is flat.

Finally a bounded $C^2$ boundary on which a nonzero Helmholtz field vanishes cannot have a flat open patch if the field is entire. Write the plane of the patch as $z=0$ in real orthonormal coordinates $(y,z)$. The field vanishes on the whole plane by analyticity. Suppose the relatively open set of wall points locally in that plane has a frontier point on the wall. There the tangent plane is still $z=0$. Use a graph $z=\psi(y)$ in a small ball and let $O$ be the interior of $\{\psi=0\}$ there. There are points with $\psi\ne0$ arbitrarily close to the frontier. Choose such a point so close that the ball about it of radius its distance to $\overline O$ has closure in the chart. It touches $\overline O$ at some $y_*$ with $\psi(y_*)=0$, $\nabla\psi(y_*)=0$. Points where $\psi\ne0$ are dense inside the ball since it misses $O$.

Divide the analytic field by $z$ near $(y_*,0)$. The quotient is zero on the graph over this ball by continuity. If $P_r$ is the first nonzero homogeneous Taylor term of $u$ at the contact, then $P_r$ is harmonic and divisible by $z$. Along every inward direction $\xi$ into the ball we have $\psi(y_*+t\xi)=o(t)$. The leading term of the quotient gives $\partial_z P_r(\xi,0)=0$ on this open cone, hence everywhere. Together with $P_r(y,0)=0$ this forces $P_r=0$ by the harmonic equation, a contradiction. The locally flat part would therefore fill a whole compact connected component, impossible since that component would be open and closed in the plane. This proves the lemma.

Apply the lemma to (4), whose atomic part was proved nonzero. In the plane, any $C^2$ wall in the zero set of the nonzero real analytic Helmholtz field (4) is analytic. At a zero of order $r$ divide its polar Taylor expansion by the radial power of degree $r$. The leading angular harmonic has simple zeros, giving analytic branches by the implicit function theorem, with distinct tangent lines after opposite rays are joined. A regular $C^1$ wall must follow one such branch through the point. This completes Theorem 1.

## 3. Any number of measurements in the presence of one algebraic patch

For a sound-soft obstacle with the patch in Theorem 1 and **any** finite list of distinct directions $d_1,\ldots,d_m$, with no condition on their linear span or opposite pairs, the following $2m$ functions are complex linearly independent.
$$
                   F_{d_j},\quad JF_{d_j},\qquad 1\le j\le m.        \tag{8}
$$
In fact the $m$ original columns are independent even modulo the range of the far-field operator on smooth densities. A nontrivial relation modulo that range would give (5) vanishing on the wall by exterior uniqueness and Rellich's lemma. For (8), let $T$ now denote the span of the $m$ columns. Any nonzero intersection with $JT$ would contain a nonzero $J$-fixed vector. By the same calculation as (3)–(4), with the sum over $m$ terms, this produces an entire field vanishing on the wall. Its atomic part is nonzero by the adjoint pairing argument, again contradicting the lemma.

For a matching pair with this patch on either side, the $2m$ real and imaginary parts on $C$ are independent and their span contains no nonzero entire restriction. Indeed an entire extension of a combination from $C$, even the zero extension, implies (3) on the native exterior. Now (8) makes the combination trivial. Thus
$$
                                 h\ge 2m+t .
$$
In this conclusion $t$ still counts **all** entire extensions, with no growth hypothesis, and the patch need not meet the chosen region $C$.

There is also a consequence for $L=(F_1-F_2)^*(F_1-F_2)-(F_1-F_2)(F_1-F_2)^*$ with $F_i$ now the two full far-field operators. If the $m$ directions lie on $l$ distinct unoriented lines, each sign count of $L$ is at least $2l$. Use the proof of [Theorem 2 here](cancellation-on-independent-lines.md) on the $2l$ signed directions. The original and reversed inputs still realize all the atomic coefficients and the lemma gives $e=0$ on that whole support. No independence of the lines is needed in this argument.

**What worked.** The measured combination whose normalized pattern is fixed by $J$ has an entire real part, determined explicitly. The plane term along one coordinate bounds imaginary displacements on every sheet of a continued algebraic graph. This reduces a putative curved patch to a straight line plus a convergent correction. The frequencies of the correction from the sphere cannot cancel those from the atoms.

**Where this stops.** Rank four in (1) is compatible with a single obstacle and the necessary conditions do not exclude two. At rank three a membership test in the nodal set of (4) is only necessary. The remaining total fields would also have to vanish on the proposed walls and agree in the common exterior.

[Checks](check_entire_fields.py) illustrate the two angular ranks, the phase separation on the continued sheets, and the group cancellation calculation in (7).
