# Weak common obstacles at every fixed exterior radius

We extend the [first-contact theorem](first-contact-with-weak-obstacles.md) to every finite limiting nearest radius strictly larger than the outer wall radius $b$. In particular the proof includes the transition $r=b^2/a$ where the reflected outer circle first touches the inner one. The method is to stop at a fixed change of the **physical gradient**. This happens before a fixed change of the value. It also gives a local comparison of the different real fields near an arbitrary collection of small obstacles.

## 1. Result

Use the plane, $k=1$, and the [circular pair of orders 1 and 20](two-prescribed-annulus.md). Let $K,W$ have $C^2$ radial graphs tending in $C^2$ to the circles of radii $a,b$ respectively. Take a nonempty collection $C$ of common components. All obstacles are sound-soft and admissible with separated components and connected exteriors. Write
$$
 r_C=\min_{\overline C}|x|\longrightarrow r,\qquad b<r<\infty,
 \qquad t=\min_{h=1\ {\rm a.e.\ on}\ C}\|h\|^2_{H^1(\mathbb R^2)}.
$$
Let $p_j^0$ be the reference regular inputs and $w_j^0$ their outgoing corrections, so
$$
    U_j^*=p_j^0+w_j^0=Z_j(s)e^{ij\theta},\quad
    Z_j=c_j J_j+s_jY_j,\quad Z_j(a)=Z_j(b)=0,\qquad j=1,20.
$$
Here $(s,\theta)$ are polar coordinates, $c_j,s_j$ are real, $c_j^2+s_j^2=1$. Write $q_{j,d}=Z_j'(d)$.

**Theorem.** For $j=1,20$ let $I_j$ be regular Helmholtz inputs on disks containing a fixed disk of radius larger than $r$ and the $20$-neighborhood of $\overline C$. Assume uniform convergence $I_j\to p_j^0$ on the fixed disk and
$$
                t\big(1+\max_j\sup_{\operatorname{dist}(x,C)<20}|I_j(x)|\big)
                             \longrightarrow0 .                    \tag{1}
$$
The outgoing corrections for $K\cup C$ and $W\cup C$ cannot agree for both inputs along this sequence. There is no uniform bound required on the number of components or the outer extent of $C$.

In particular this applies to the two prescribed plane waves and [calibrated distant arrays](perturbations-on-a-growing-disk.md) when $C$ lies inside radius $R/4$ and
$$
    t\sqrt{1+\min(r_+,M)}\longrightarrow0,\qquad
                        r_+=\max_{\overline C}|x| .                 \tag{2}
$$
The two central walls may move independently subject to the stated convergence. For bounded $r_+$ it suffices that $t\to0$ and that the nearest radius stays a fixed positive distance above $b$. The latter formulation follows by taking subsequences.

## 2. A radial check at the reference

Use $z=x_1+ix_2$ and $v=x_1-ix_2$ as independent complex coordinates. For the two fields and their physical conjugates in order $m=1,-1,20,-20$ put
$$
 \Phi_m^0(z,v)=(z/\sqrt{zv})^m Z_{|m|}(\sqrt{zv}),\qquad
 V_m=Z_{|m|}(r).
$$
We need the following facts, with $z_*=b^2/a$, $\lambda=a/b$ and the spans taken over the complex numbers.
$$
\begin{aligned}
 &V\ne0,\\
 &V\notin\operatorname{span}\{Q_b\} &&(r>b),\\
 &V\notin\operatorname{span}\{Q_b,Q_a\} &&(r\ge z_*),\\
 &(Q_b)_m=q_{|m|,b}(r/b)^m,\qquad
      (Q_a)_m=q_{|m|,a}(\lambda r/b)^m .
\end{aligned}                                                       \tag{3}
$$

First we check $V\ne0$ on the whole half-line. For $j=1,20$ put $f_j(s)=\sqrt{s}\,Z_j(s)$ and let $(\sin\alpha_j,\cos\alpha_j)$ be the unit vector in the direction $(f_j,f_j')$. The radial equation and uniqueness give continuous angles with
$$
 0<\alpha_j'=1-\frac{j^2-1/4}{s^2}\sin^2\alpha_j\le 1
                                                 \qquad(s\ge b).
$$
From $b$ to $29$ neither angle can advance by $\pi$. On $[29,500]$ the [interval check](check_exterior_radii.py) subdivides until at each midpoint some $|\sin\alpha_j|$ exceeds the half-length. This certifies all 436 resulting intervals since each sine is 1-Lipschitz. At $500$ the absolute sine of the angle difference exceeds $0.98$. The subsequent variation of the difference is at most $401/500$ by integrating the two error terms, so that sine cannot vanish. The code uses the [certified box](check_center_value.py) for $a,b$ and evaluates with real balls. The vector for each angle uses the radial combination vanishing at $a$, up to sign.

The second assertion follows from the two opposite labels of a nonzero order. For the third, set $x=b/r$. Membership would give some $X,Y$ with
$$
             q_{j,b}X-q_{j,a}\lambda^{\pm j}Y=x^{\pm j}Z_j(r).
$$
Elimination gives $X=(q_{j,a}/q_{j,b})(\lambda^j-x^{2j}\lambda^{-j})Y/(1-x^{2j})$. For $x<\lambda$ the two multipliers have opposite signs since $q_{1,a}/q_{1,b}>0$ and $q_{20,a}/q_{20,b}<0$ by the certified radial levels. Thus $X=Y=0$, impossible. At $x=\lambda$ one only gets $X=0$, so the two ratios $Z_j(z_*)/q_{j,a}$ would have to agree. The same interval check puts them in $(0.69,0.70)$ and $(0.16,0.17)$ respectively. This proves (3).

## 3. A common direction for the change of the four gradients

Suppose there is an exact match. Rotate a nearest point of $\overline C$ to the positive real point $r_C$, multiplying the inputs by constant phases to leave the references unchanged. Write the smaller total fields as
$$
             u_j=I_j+w_j+R^+\sigma_j .
$$
Here $w_j$ radiates from $K$, $R^+$ is convolution by $(i/4)H_0^{(1)}$ and $\sigma_j$ is the source on $C$ at input $I_j+w_j$. By (1) and [the source estimate (12)](perturbations-on-a-growing-disk.md),
$$
                   \|\sigma_j\|_{\rm TV}=o(1),\qquad
                    I_j+w_j\longrightarrow U_j^*
$$
in $C^1$ near the limiting point $r$ and on compact subsets of the fixed disk outside the inner circle. Indeed one first solves for the central outgoing data on a circle strictly between $a$ and $b$. The central scattering operator is uniformly bounded there for inputs on a slightly larger disk of radius less than $r$. Its radiation near $C$ is controlled by these data by Green representation, using a cutoff neighborhood of width less than the separation if necessary. In (12) the cutoff may have any fixed positive margin, with constants depending on it. Conversely the radiation from $C$ on this central disk is bounded by a constant times the total variation of its sources. The map back to the central data has norm $O(t)$ and the direct term from $C$ tends to zero by (1). This proves the claims by the usual continuous dependence at the circle. The data for the central scattering operator converge on its disk, so for the full fields we also have $C^1$ convergence up to the moving inner edge on any smaller radial sector ending strictly before $r$, by [the boundary estimates in Section 1 here](continuation-through-the-inner-wall.md). The match gives zeros on both walls by exterior uniqueness.

Write $\partial=\tfrac12(\partial_{x_1}-i\partial_{x_2})$. Initially work with the four **real** fields, the real and imaginary parts of $u_j$, allowing sign changes. By (3) choose one of them, $u_0$, with reference value $U_0^*(r)>0$. The index 0 here selects one real field. For any of these fields use $u,U^*$ for its actual and reference values. Fix $d$ with $b<d<\min(r,z_*)$. Choose a sufficiently small constant $\eta>0$ independent of the sequence, to be specified by the continuation estimates. Stop on the ray at the first $s_e\ge d$ such that
$$
                  |\partial(u_0-U_0^*)(s_e)|=\eta .               \tag{4}
$$
Then $s_e<r_C$ exists and $s_e\to r$. Indeed the gradient difference tends to zero on every initial compact interval, whereas at $r_C$ the value of $u_0$ is zero. A bounded gradient difference all the way would imply convergence of the value there, by integration starting arbitrarily close to $r$.

We prove uniformly for $d\le s\le s_e$ that
$$
 \begin{aligned}
      u(s)-U^*(s)&=o(1),\\
 \partial(u-U^*)(s)&=
      \frac{U^*(r)}{U_0^*(r)}\,\partial(u_0-U_0^*)(s)+o(1).
 \end{aligned}                                                     \tag{5}
$$
The second assertion needs proof even though the source norms tend to zero. The differentiated kernel can be arbitrarily large.

Extend the fields by zero on $C$. This is the extension given by the source representation, since the minimum-norm projection used in (12) prescribes values throughout $C$. Equivalently one may use uniqueness in each component for small $t$ by the Dirichlet area bound. For each real field define the signed measure $\nu_u$ as the corresponding real or imaginary part, with the chosen sign, of $-\sigma_j$. Thus $(\Delta+1)u=\nu_u$ in a fixed small disk about $r$, where there is no central wall. In this disk the measures are boundary measures, with densities given by the derivative from the zero boundary towards the fluid. The real singular kernel for $u$ is
$$
                    \frac{1}{2\pi}\log|x-y|\,d\nu_u(y).
$$
More precisely $u-U^*$ is this integral over sources in a slightly larger fixed disk plus an error tending to zero in $C^1$ on the smaller disk. This follows from the [order-zero series](https://dlmf.nist.gov/10.8#E2), since the remaining real kernel has bounded first derivatives, the imaginary kernel is smooth, and distant contributions have bounded kernels and derivatives. The representation holds also at boundary points by continuity for each configuration.

Choose a small disk $D$ centered at $r$, its radius in a fixed interval of positive lengths, so that its circumference lies in the fluid with $u_0$ bounded below by a positive constant and all four fields uniformly bounded there. To see this, take the interval small enough that $U_0^*>0$ throughout with a fixed margin. Average over the radii the supremum on each circle of the absolute logarithmic potentials. The average is $o(1)$ because the logarithmic singularity is bounded in absolute value by a constant plus $\log^+(1/|\rho-|y-r||)$ on the circle of radius $\rho$, integrable in $\rho$ uniformly in $y$. Positive values exclude the zero extension. The radius may vary with the configuration. Take the disks small enough that their first Dirichlet eigenvalues exceed 1. The maximum principle in $D\setminus\overline C$ applied to $u_0$ and $C_0u_0\pm u$ now gives
$$
            \nu_0:=\nu_{u_0}\ge0,\qquad |d\nu_u|\le C_0\,d\nu_0
                        \quad\text{in }D.                         \tag{6}
$$
Indeed the inequalities for the functions give those for their inward fluid derivatives since the functions vanish on the same walls. The maximum principle here follows by testing the negative part and extending it by zero to the disk.

It suffices to prove (5) along any sequence of $s\le s_e$ tending to $r$. Use first the scalar stop (4). For all sufficiently small $\rho>0$ we have
$$
                          \nu_0(B_\rho(s))\le C_1\rho .             \tag{7}
$$
In fact evaluate the radial derivative at $x=s-2\rho\ge d$, in the central part of $D$. The logarithmic derivative there, with sign reversed and multiplied by $2\pi$, integrates
$$
          \frac{\Re y-x}{|y-x|^2}
           =\frac{|y|^2-x^2}{2x|y-x|^2}-\frac1{2x}
$$
against $\nu_0$ in $D$. This integral is bounded by (4) and the smooth error estimate. The integrand is at least $-1/(2x)$ since $|y|\ge r_C>s$, and at least $1/(9\rho)$ on $B_\rho(s)$. Positivity and small total mass give (7). The upper bound on $\rho$ is fixed so all these smaller disks and test points have a uniform margin in $D$.

By (6)–(7), the absolute logarithmic integrals at $s$ from distances less than $\rho$ cost $O(\rho(1+|\log\rho|))$, by dyadic summation. The remaining integral tends to zero for each fixed $\rho$. This proves the value assertion and gives $u_0(s)\ge c>0$.

For the derivative, put $\beta=u(s)/u_0(s)$ and $w=u-\beta u_0$. We improve (6) to
$$
          |d\nu_w|\le C_2\rho(1+|\log\rho|)\,d\nu_0
                                \quad\text{on } B_\rho(s).       \tag{8}
$$
Indeed choose a circle centered at $s$ of radius between $\rho$ and $2\rho$ on which each field differs from its value at $s$ by at most $C_3\rho(1+|\log\rho|)$. For sources within $4\rho$ the preceding radial averaging argument costs this much by (7), using the average over an interval of length $\rho$ and also the bound at $s$. Further sources cost at most $C\rho/|y-s|$ each in the difference. Sum over dyadic annuli using (6)–(7), then use the total masses for distances bounded below. The smooth part costs $O(\rho)$. The circle can be chosen for all fields together by averaging the sum. Thus $u_0$ stays positive there and $w$, which vanishes at $s$, is bounded by the indicated small multiple of $u_0$. Comparison inside this circle as in (6) proves (8).

It follows that the derivative of the logarithmic potential of $\nu_w$ at $s$ tends to zero. Inside distance $\rho$ its absolute integral is at most $C\rho(1+|\log\rho|)$ by summing (7)–(8) with the inverse-distance kernel. Outside this distance use the small masses for fixed $\rho$. The smooth errors tend to zero in $C^1$ and $\beta\to U^*(r)/U_0^*(r)$. In this calculation $\beta$ is held constant when differentiating at $s$. This proves (5).

## 4. Following the outer zero to the inner wall

Return to the four complex rows and denote the continued fields by $\Phi$, so $\Phi_{zv}=-p\Phi$, $p=1/4$. Write
$$
  e(s)=\partial(u_0-U_0^*)(s)/U_0^*(r).
$$
For the positive real horizontal coordinate $s$ from $d$ to $s_e$ and the second coordinate $v$ on the fluid side from the conjugate inner edge to a neighborhood of $b$, we have
$$
 \begin{aligned}
       \Phi(s,v)-\Phi^0(s,v)&=o(1),\\
       \Phi_v(s,v)-\Phi_v^0(s,v)&=o(1),\\
       \Phi_z(s,v)-\Phi_z^0(s,v)&=e(s)V+o(1).
 \end{aligned}                                                     \tag{9}
$$
Use a fixed narrow sector near the positive radius for $\bar v$, including its inner edge on $\partial K$ and ending strictly before $r$. For $z$ in the same fixed sector all first derivatives converge. Beyond the sector use a thin neighborhood of the real segment to $s_e$. Its width may depend on the configuration.

Here are details of these product bounds. Use a simply connected fluid patch made of the sector and a narrow tube about the radial segment, stopping short of $r_C$. On its product with the reflected patch the continuation is obtained as in [Section 1 of the inner-wall proof](continuation-through-the-inner-wall.md). On paths in the physical fluid from $\bar v$ to $s$ use first the fixed sector and then the ray. On the fixed part the physical differences converge in $C^1$ up to the boundary. On the ray they converge uniformly and their first derivatives tend to zero in $L^1$ by (4)–(5), since there is uniform convergence on every strict initial subinterval. Thus the product values converge uniformly by [the triangle integral (6)](finite-data-for-nested-matches.md). Its initial terms use only a diagonal value and the integral of a diagonal derivative, and the iterates are bounded by a series with denominator $(2n)!$ for bounded path length. Integrating the mixed equation from the diagonal gives the derivative assertions. In particular the starting derivative in the horizontal variable is $\partial u_j(s)$, or $\partial\overline{u_j}(s)$ in a conjugate row, so (5) gives the same scalar $e$ in all four rows. These estimates extend to the edges by continuity. For bounds on the thin tube we may shrink its width for each configuration using continuity, retaining the stated uniform value convergence and the uniform derivative bounds.

At $z$ near $b$ the outer wall gives a common zero $v=T(z)$ near $v_0(z)=b^2/z$. Indeed the first row has a simple zero in $v$, and the other rows vanish there by holomorphic uniqueness from the physical arc. Follow this graph along the positive ray up to $s_e$ or its first contact with the conjugate inner edge, whichever comes first. While in the fluid,
$$
 T(s)-v_0(s)=o(1),\qquad
               T'(s)-v_0'(s)=O(|e(s)|)+o(1).                    \tag{10}
$$
For this assertion the estimates on the first compact part before $d$ use ordinary $C^1$ convergence. Afterwards use (9). The reference first-row derivative in $v$ at its root stays nonzero on the compact parameter interval. In a small fixed neighborhood of that root the modulus of the reference first row bounds the distance to it from below by a fixed multiple. This gives the first estimate by continuity along the path, and implicit differentiation gives the second. Thus no other loss of the graph is possible. For each configuration the derivative bound gives a limit at a first contact. All other rows still vanish, and the differentiated identities hold there by continuity.

If $s_e$ is reached in this way, including contact exactly at $s_e$, we get
$$
                   \Phi_z(s_e,T)+T'(s_e)\Phi_v(s_e,T)=0 .
$$
At the limit the two reference derivatives are multiples of $Q_b$. By (4) and (9) this puts $V$ in its span, contradicting (3) after taking a subsequence for $e(s_e)$ and $T'(s_e)$. This already suffices when $r<z_*$.

## 5. Passing the contact and finishing the proof

Otherwise write $\xi$ for the first horizontal contact point, $v_c=T(\xi)$ and $I_c=\bar v_c\in\partial K$. Then
$$
             \xi\to z_*,\qquad I_c,v_c\to a,\qquad r\ge z_* .
$$
In particular the length after contact can tend to zero. The following argument uses no lower bound on that length.

For the horizontal variable $U$ take the physical sector with its inner edge, extended by the thin tube through $s_e$ from Section 4. Choose the fixed sector to include an interior neighborhood of the positive interval from just above $a$ through $\max(b,\lambda^2 r)$, ending strictly before $r$. Take a fixed real anchor $c$ inside it. Use $z$ for the moving outer coordinate, $I$ for the inner one, and $v$ for their common second coordinate. Start with
$$
       P(U,\xi)=\Phi(U,v_c)-\Phi(c,v_c),\quad
                  I(\xi)=I_c,\quad v(\xi)=v_c .
$$
Set $(\mathcal J_I P)(U)=\int_c^U(P(w)-P(I))\,dw$. As in [the two-zero equations](first-contact-with-weak-obstacles.md), use
$$
 \begin{aligned}
    P_z&=-p v'\mathcal J_I P,\\
    P_U(I,z)I'+p\big((\mathcal J_I P)(z)-(\mathcal J_I P)(I)\big)v'
                     &=P_U(z,z),\\
    P(z,z)-P(I,z)&=0 .
 \end{aligned}                                                     \tag{11}
$$
Here $P_U$ differentiates in the first argument alone. On an actual pair of zeros the first line follows by integrating the mixed equation for $\Phi(U,v)-\Phi(c,v)$, and the second by differentiating the third. Use rows $1,-1$ to solve for the derivatives. At
$$
     v_0=b^2/z,\qquad I_0=\lambda^2 z,\qquad
     P^0(U,v_0)=\Phi^0(U,v_0)-\Phi^0(c,v_0)
$$
the columns on the left are
$$
         \Phi_z^0(I_0,v_0),\qquad
                    \Phi_v^0(I_0,v_0)-\Phi_v^0(z,v_0).           \tag{12}
$$
The first is a nonzero multiple of the vector $Q_a$ of (3) with $z$ replacing $r$, and the second a linear combination of this and the corresponding $Q_b$ with nonzero outer coefficient. The opposite order-one labels make the two vectors independent because $\lambda\ne1$. Invertibility is uniform on the fixed compact interval. One can also solve the differentiated row equations with $I$ as parameter for $dz/dI,dv/dI$, since $I_0'=\lambda^2\ne0$.

### Starting at a boundary point

We justify the switch of variables. The initial $I_c$ is on the edge, so interior existence alone would be insufficient. By (9)–(10) and small fixed $\eta$, the first row has nonzero derivative in $z$ at $(\xi,v_c)$. For $v$ on the fluid side near $v_c$ there is a simple outer root $z=Z(v)$, $C^1$ up to the edge. For each configuration use a sufficiently small circle in the $z$ variable around $\xi$ inside the tube and the simple-root formula. This root is common to all rows, by agreement with the preceding branch on an open subset and the identity theorem on the fluid side. In particular on a short arc of $\partial K$ parametrized by $I$ near $I_c$ we have
$$
           v=\bar I,\qquad z=Z(\bar I),\qquad
          P(U)=\Phi(U,\bar I)-\Phi(c,\bar I).
$$
These data satisfy the equations with parameter $I$, with boundary derivatives taken along the arc divided by its complex velocity. Explicitly the first equation uses $dv/dI$, and the middle becomes
$$
      P_U(z)\frac{dz}{dI}
        -p\big((\mathcal J_I P)(z)-(\mathcal J_I P)(I)\big)
                      \frac{dv}{dI}=P_U(I).                     \tag{13}
$$
The two-row matrix is invertible at contact by the reference calculation and (9), taking $\eta$ small.

Apply the [one-sided integration argument of Section 2 here](continuation-through-the-inner-wall.md) with independent variable $I$. For precision, give $P$ the norm $\sup|P|+\sup|P_U|$ on the closure, with holomorphy in the interior. Evaluation at the parameter $I$ is bounded up to the edge. Evaluation at the moving $z$ is locally Lipschitz in the state since $z$ is interior, with constants allowed to depend on the tube. The primitive operators are bounded by path lengths. Therefore the right hand sides after solving (13) are continuous up to the edge, holomorphic inside, and locally Lipschitz in $(z,v,P)$. On a short fluid patch of diameter $\delta$ based at $I_c$, paths from $I_c$ have length at most $C\delta$ by the graph description of the boundary. Integration and contraction give a solution up to the edge, agreeing with the boundary data by uniqueness along the arc. Primitives on the simply connected patch extend to the arc by the same short paths. In particular all four zero differences vanish inside, since they vanish on the arc and extend by zero across it by Morera's theorem.

The derivative $dz/dI$ at contact is within $O(\eta)+o(1)$ of $1/\lambda^2$ by (9) and (13). The image of the fluid patch contains an initial rightward real interval from $\xi$. Indeed its inward fluid direction tends to the positive real direction in the $I$ plane, and the map is $C^1$ up to the edge with differential close to positive dilation there. The ordinary local inverse theorem applies after $C^1$ extension across the graph, for example by reflection with matching first derivatives in flattened coordinates. Thus one can use $z$ in (11) immediately to the right of $\xi$. All four identities in the last line persist by holomorphic uniqueness. This step does not assume a uniform analytic extension of the inner wall.

### Estimates after the switch

We show on $[\xi,s_e]$ that
$$
 \begin{aligned}
  |I-I_0|+|v-v_0|+\|P-P^0(\cdot,v)\|_\infty &=o(1),\\
         |I'-I_0'|+|v'-v_0'|&\le C|e(z)|+o(1).
 \end{aligned}                                                     \tag{14}
$$
The constants can be taken uniform for sufficiently small fixed $\eta$. Let $F=P-P^0(\cdot,v)$ and let $N$ be the sum on the first line of (14). Start while $N$ is small, $I$ is in the fixed sector and the derivative deviations are below a small fixed constant. At contact these conditions, with $I$ initially on the edge, follow from (9), (11)–(13) and small $\eta$.

Since $\Phi^0(a^2/v,v)=0$, subtraction in the first equation of (11) gives
$$
        F_z=-p v'\left(\mathcal J_I F-(U-c)\Phi^0(I,v)\right).
$$
All horizontal paths have bounded lengths and $|\Phi^0(I,v)|\le C N$. Thus both $F_z$ and $\partial_z F_U$ are bounded by $C N$ on the whole domain, the latter by differentiating the displayed primitive. In particular
$$
 \begin{aligned}
  \|F\|_\infty &\le o(1)+C\int_\xi^z N(t)\,dt,\\
  F_U(U,z)&=F_U(U,\xi)+O\left(\int_\xi^z N(t)\,dt\right).
 \end{aligned}
$$
In evaluating the second line at $U=I(z)$ the initial term is $o(1)$ uniformly in the fixed sector. At $U=z$ it is $e(z)V+o(1)$ by (9). The derivative matrix on the left of (11) therefore differs from (12) by at most
$$
                     o(1)+C\left(N(z)+\int_\xi^z N(t)\,dt\right).
$$
For the primitive column this follows directly by uniform convergence of the values, the smoothness of the reference and the moving endpoints. Thus for small initial bounds the matrix remains invertible and
$$
 |I'-I_0'|+|v'-v_0'|\le
           C\left(|e(z)|+N(z)+\int_\xi^z N(t)\,dt\right)+o(1).
$$
Integrate and use the first estimate for $F$ and the bounded interval length. Since $\int_d^{s_e}|e(s)|\,ds=o(1)$, Gronwall's inequality gives $N=o(1)$, proving (14).

Choose the allowed derivative deviation smaller than $\lambda^2/4$, then take $\eta$ small enough to improve this bound in (14). Near the initial inner edge write the sector as $\Re I>f(\Im I)$ with $|f'|\le1$ by taking a short arc. Then $\Re I-f(\Im I)$ is strictly increasing until $I$ leaves this small neighborhood, since $I'$ is close to $\lambda^2$. Afterwards $I_0$ has a fixed margin in the sector and $I$ stays close to it. More explicitly one may use the edge graph on a fixed small parameter interval after contact, and on the remainder use $I_0=\lambda^2 z$ and $\xi\to z_*$. Thus there is no return to the edge. For each configuration the remaining path of $z$ is interior to the tube and on interior subintervals the same local integral equation gives continuation. The bounds on $F,F_U$, the derivatives and the inverse matrix preclude loss of the solution before $s_e$. This proves (14) even when $s_e-\xi\to0$.

At $s_e$ take a subsequence so $I',v'$ and $e(s_e)$ have limits. The two columns in (11) converge to (12) at $z=r$. Its right hand side is
$$
              \Phi_z^0(s_e,v_0(s_e))+e(s_e)V+o(1)
$$
by the estimate for $F_U$. All four differentiated identities hold. The first term tends to a multiple of $Q_b$, so (4) forces $V\in\operatorname{span}\{Q_a,Q_b\}$. This contradicts (3) and completes the proof.

## 6. The two prescribed plane waves

Under (2) remove the distant disks $A_R$ as in [the plane-wave application of the growing-distance proof](first-contact-at-growing-distances.md). If the full patterns match, the total normal traces on $A_R$ agree. Its radiation added to each plane wave gives a common regular input $I_j$ on the disk of radius $R/3$. We spell out the estimates because here the nearest radius need only stay above $b$.

Use equations (14)–(16) of [the growing disk proof](perturbations-on-a-growing-disk.md), taking the central data circle and the disk for the central scattering problem strictly between $b$ and $r$. Take the cutoff around $C$ narrower than the remaining separation. With $B=\sqrt{1+\min(r_+,M)}$, the direct fields $V_j$ from the plane waves and distant array are bounded by $C_0B$ on the $20$-neighborhood of $C$ and converge to $p_j^0$ on each fixed disk. The return through $A_R$ from central outgoing data and from a source on $C$ has norm $O(\sqrt{M/R})$ on the disk of radius $R/3$, measured against the sum of the central data norm and source total variation. The source estimate on $C$ costs $O(t)$ times the incident norm on the cutoff neighborhood. The reverse estimate from $C$ to the central disk is bounded by fixed separation. Hence the central data are bounded and the source norms are $O(Bt)$, by absorption as in (16). These estimates precede any analytic parametrization of the moving walls. Adding the returns to $V_j$ gives the claimed convergence for $I_j$ and (1). Subtraction of the common distant contribution gives the local match excluded above.

**What worked.** Stopping at the first change in one gradient bounds the amount of boundary measure in every small disk there. Comparison on smaller and smaller surrounding circles then forces the changes of all gradients to be proportional at that point. This allows one to switch from one zero to two at the actual inner edge, even when the available interval after the switch shrinks to zero.

**Limit.** The nearest radius here has a finite limit strictly larger than $b$. At $r=b$ the reference vector vanishes. The proof also relies on the reference fields of the circular example and does not resolve the two-wave question for unrestricted obstacles.
