# How accurately can a positive angular average cancel an incident wave?

In the planar construction the array produces a field close to a
circular harmonic near the central pair. Part of its job is to cancel
the original traveling wave there. A natural approximation subtracts
an average of waves from directions close to that of the incident wave.
Here we allow arbitrary positive probability distributions for that
average, different for the two incidences, and arbitrary ratios between
angular spread and propagation distance. We obtain a lower bound on
the error in the **measured** second far field when the first one
matches exactly and the array sends little of the central radiation
back to the center. The order of that bound is attained by actual
sound-soft disks.

## 1. Statement and scope

Use $k=1$ and the [circular crossing](two-prescribed-annulus.md)
with radii $a<b$ and angular orders $1,n$ where $n=20$. Denote by
$p^0_j=(c_j+i s_j)J_j(r)e^{ij\theta}$ the two reference regular inputs,
where $Z_j=c_jJ_j+s_jY_j$ has zeros at $a,b$ and $c_j^2+s_j^2=1$.
Here $j=1,n$ labels the **two** waves. Write

$$
 d(\alpha)=(\cos\alpha,\sin\alpha),\qquad P_\alpha(x)=e^{id(\alpha)\cdot x}.
$$

Fix distinct incident directions $d(\alpha_j)$, including possibly
opposite ones. We consider sequences indexed by an implicit parameter.
The central walls $K,W$ approach the circles in $C^2$ as radial graphs.
A common array $A$ lies outside $\overline B_{2L}$ for a fixed
sufficiently large $L>b^2/a$. All full obstacles are sound-soft with
connected exteriors, and the array and central pieces have positive
separation. Let $X$ be the regular Helmholtz fields on $\overline B_L$
with the supremum norm. Let $Y$ be the space of outgoing Cauchy pairs
on a fixed circle $b<r_0<L$, with the sum of the two supremum norms
and completion as in the [observation formula](two-prescribed-finite-receivers.md).

Write $p_j\in X$ for the **actual** incident field at the center in
the smaller configuration $A\cup K$. This includes the incident plane
wave and all radiation from the array, with multiple scattering. Let
$S_D$ denote the outgoing correction for a central obstacle $D$ and
$T:Y\to X$ the field scattered back by $A$ when illuminated by an
outgoing central field. As before $F$ is the difference of the two
full complex far fields of $A\cup K$ and $A\cup W$.

For $R>2L$ and also $R=\infty$ put

$$
 G(R,\alpha,x)=\frac{\sqrt R\,e^{-iR}}{\kappa}
 H_0^{(1)}(|x+R d(\alpha)|),\qquad
 G(\infty,\alpha,x)=P_\alpha(x),\qquad
 \kappa=\sqrt{2/\pi}\,e^{-i\pi/4}.
$$

The finite-radius expression is a normalized point source. For each
$j$ take a **positive probability measure** $M_j$ on offsets
$s\in\mathbb R/(2\pi\mathbb Z)$ and radii $R$, with the smallest
allowed radius tending to infinity. Define

$$
 b_j=\int\sin s\,dM_j,\qquad
 v_j=\int(1-\cos s)\,dM_j,\qquad
 t_j=\int R^{-1}\,dM_j,\qquad
 \sigma=\max_j (|b_j|+v_j+t_j).
 \tag{1}
$$

Use $1/\infty=0$. Suppose $\sigma>0$ tends to zero and in $X$

$$
 p_j=p_j^0+u_j+P_{\alpha_j}
     -\int G(R,\alpha_j+s,\cdot)\,dM_j
     +\sigma\int P_\beta\,dN_j(\beta)+o(\sigma).
 \tag{2}
$$

The regular fields $u_j$ have a common finite bound on their angular
orders and are $O(\sigma^\delta)$ for some fixed $\delta>0$. The
complex measures $N_j$ have bounded total variation and satisfy

$$
 \lim_{\eta\downarrow0}\limsup_{\sigma\to0}
       |N_j|(\{|\beta-\alpha_j|_{S^1}<\eta\})=0 .
 \tag{3}
$$

Thus one may use extra smooth angular corrections of order $\sigma$
with uniformly bounded densities, for instance. Positivity applies
to the normalized averaging term in (2). It is an assumption on the
local fields, **not** a consequence of the Dirichlet condition.

**Theorem.** If the first complete patterns agree along the sequence,
then

$$
 \liminf_{\sigma\to0}
      \frac{\|(S_K-S_W)p_n\|_Y}{\sigma}>0.
 \tag{4}
$$

In particular the two complete patterns cannot both agree for
arbitrarily small $\sigma$. If in addition $\|T\|_{Y\to X}\to0$, then

$$
 \liminf_{\sigma\to0}
      \frac{\|F(\cdot,d(\alpha_n))\|_{L^2(S^1)}}{\sigma}>0.
 \tag{5}
$$

The constants may depend on the family. For symmetric averages of
plane waves with small offsets, $\sigma$ is comparable to the larger
mean square offset. There is no assumed limiting profile after
rescaling the angles. This differs from the [diffraction argument](escaping-arrays-and-diffraction.md),
which permits complex weights in the concentrating term but places
more restrictions on its spatial scales.

## 2. What the normalized angular error looks like

Pass to any subsequence and then a further one so that

$$
 b_j/\sigma\to B_j,\qquad t_j/\sigma\to T_j,\qquad
 (1-\cos s)M_j/\sigma\rightharpoonup \nu_j
       \quad\text{in the angular variable},\qquad
 N_j\rightharpoonup N_j^* .
$$

Here the third convergence means the marginal after integration in
$R$. These limits exist by boundedness on the compact circle.
The $\nu_j$ are positive, $T_j\ge0$, and $N_j^*$ has no atom at
$\alpha_j$ by (3). We have

$$
                \max_j (|B_j|+\nu_j(S^1)+T_j)=1.
 \tag{6}
$$

The first two terms of the [normalized source expansion](escaping-arrays-and-diffraction.md)
are, uniformly on the fixed disk,

$$
 G(R,\alpha,\cdot)=P_\alpha
   -\frac{i}{2R}(\partial_\alpha^2+1/4)P_\alpha+O(R^{-2}).
$$

The integral of $R^{-2}$ is $o(\sigma)$. In the term with $1/R$
we may use $\alpha_j$ in place of $\alpha_j+s$ with error $o(\sigma)$.
Indeed the measures $R^{-1}M_j/\sigma$ have bounded mass, and their
mass off every neighborhood of zero tends to zero by (1) and
$\sup R^{-1}\to0$. Write primes for angular derivatives at $\alpha_j$.
Then $(p_j-p_j^0-u_j)/\sigma\to f_j$ in $X$, where

$$
 \begin{aligned}
 f_j={}&-B_jP'_{\alpha_j}
   -\int\frac{P_{\alpha_j+s}-P_{\alpha_j}-\sin s\,P'_{\alpha_j}}
                  {1-\cos s}\,d\nu_j(s)\\
 &+\frac{iT_j}{2}(P''_{\alpha_j}+P_{\alpha_j}/4)
   +\int P_\beta\,dN_j^*(\beta).
 \end{aligned}
 \tag{7}
$$

At zero the quotient is $P''_{\alpha_j}$. All these integrands are
continuous into $X$, so weak convergence gives norm convergence by
uniform approximation with finite sums of fixed vectors multiplied
by continuous scalar functions.

Let $f_{j,l}$ be the coefficient multiplying $J_{|l|}(r)e^{il\theta}$
in $f_j$. The plane wave expansion gives $f_{j,\pm N}=O(N^2)$ and,
for $N\ge1$,

$$
 \begin{aligned}
 A_j(N):=\frac{f_{j,-N}}{i^N e^{iN\alpha_j}}
   ={}&-iN B_j+
   \int\frac{1-e^{iNs}+iN\sin s}{1-\cos s}\,d\nu_j(s)\\
   &+\frac{iT_j}{2}(-N^2+1/4)
   +\int e^{iN(\beta-\alpha_j)}dN_j^*(\beta).
 \end{aligned}
 \tag{8}
$$

The quotient is $N^2$ at zero, and the bound $O(N^2)$ follows from
Taylor's theorem on $[-\pi,\pi]$. For positive orders reverse the
sign of $N$ in the angular phases and odd terms, keeping $i^N$ in
the normalization.

## 3. Moving the two walls cannot remove this error

When the first pattern matches, the auxiliary radiation for that
wave is the same in the two configurations, by equality of the
exterior Cauchy data on the common components. Thus the central
corrections agree at $p_1$. By [continuation through the inner
wall](continuation-through-the-inner-wall.md) and [the first-input
parametrization, Section 5](two-prescribed-annulus.md), the two walls
are real analytic functions of $p_1$ and one real scalar $g$ in a
neighborhood of the reference data. Here $g$ is the fixed real
linear component of the outgoing coefficient of order one specified
in that parametrization. It tends to the reference $g_0$. We retain
it as a free scalar because we have only assumed exact agreement for
the first wave.

In this parametrization define

$$
 \mathcal D_g(p)=(S_{K(p_1,g)}-S_{W(p_1,g)})p_n,\qquad p=(p_1,p_n).
$$

The map to $Y$ is real analytic by the [layer and rotation argument](escaping-arrays-and-diffraction.md).
It commutes with rotation of the inputs by
$p_j(r,\theta)\mapsto e^{-ij\gamma}p_j(r,\theta+\gamma)$ and the
corresponding rotation with order $n$ on the output. The coefficient
defining $g$ is unchanged by this action. Hence at the fixed point
$p^0$ of the rotation action, a Taylor expansion of fixed degree
in $u$ with bounded angular orders has a common finite bound on its
output orders, independent of $g$. Indeed the rotated inputs are
trigonometric polynomials in $\gamma$, as is each real multilinear
term applied to them.

Choose the Taylor degree $q$ with $(q+1)\delta>1$. Uniform Taylor
estimates in a neighborhood of $g_0$ and (7) give

$$
 \mathcal D_g(p)=L_\sigma+\sigma D_p\mathcal D_{g_0}(p^0)f+o(\sigma)
                         \quad\text{in }Y ,
 \tag{9}
$$

where $L_\sigma$ belongs to a fixed finite-dimensional space of
outgoing modes. No expansion or rate of convergence in $g$ is used.

Suppose (4) fails and take the subsequence above with left side of
(9) equal to $o(\sigma)$. The derivative in (9) has only finitely
many angular orders. We recall precisely what this implies from
[the four Fourier equations, Section 2](plane-wave-terms-at-the-crossing.md).
The two derivatives of the first correction agree, by the
parametrization. At all high angular orders those of the second
correction also agree, by the finite support just proved. Differentiating
the two zero traces therefore gives, with the **same** radial speeds
$h_a,h_b$ in all four rows,

$$
 \begin{aligned}
 M_m(l)\binom{h_{b,l}}{\lambda^l h_{a,l}}
      &=-D_m(l)(f_{m,l+m}+C_{m,l+m}),\\
 M_m(l)&\longrightarrow
       (Z'_{|m|}(b),-Z'_{|m|}(a)\lambda^m),\\
 D_m(l)&\sim (b/2)^{l+m}/(l+m)!,\qquad \lambda=a/b ,
 \end{aligned}
 \tag{10}
$$

for $m=1,n,-1,-n$. The negative labels use the conjugated regular
input, so $f_{-j,N}=\overline{f_{j,-N}}$. The coefficients
$C_{m,N}$ are $O(c^N/(N-1)!)$ for a fixed $c$ from the outgoing
or conjugated outgoing correction. These equations are obtained by
eliminating the $Y_{l+m}$ radial terms between the two circles.
They apply to the derivatives at fixed $g_0$ since the calculation
only uses the common speeds and equality of the high outgoing modes.
The two positive limiting rows are independent because the ratios
$Z'_j(a)/Z'_j(b)$ have opposite signs at orders $1,n$.

Divide (10) by $(b/2)^l/l!$. The positive rows have right sides
$O(l^{2-j})$, so after the same division the vector of wall
coefficients is $O(l)$. The two negative rows then give

$$
                 f_{1,-N}=O(1),\qquad f_{n,-N}=O(N^{1-n}).
 \tag{11}
$$

In particular both $A_j(N)$ in (8) are bounded. Their real parts,
after removing a bounded measure term, are

$$
                   \int\frac{1-\cos Ns}{1-\cos s}\,d\nu_j(s).
$$

This is where positivity matters. There is no mass at zero since
the quotient there is $N^2$. Averaging over $N=1,\ldots,H$ and using
Fatou's lemma off zero gives
$\int(1-\cos s)^{-1}d\nu_j(s)<\infty$. Put
$d\zeta_j=d\nu_j/(1-\cos s)$ off zero and give $\zeta_j$ zero mass
at zero. In (8) the only remaining unbounded terms can be the
quadratic and linear imaginary terms. Thus

$$
                   T_j=0,\qquad B_j=\int\sin s\,d\zeta_j(s).
$$

Now the **positive** order coefficients are bounded too, by (7).
Repeat (10). The divided vector of wall coefficients is now
$O(l^{-1})$ and $f_{j,-N}=O(N^{-1-j})$. In particular $A_j(N)\to0$.
But its Cesàro mean tends to $\zeta_j(S^1)$ by (8), since $\zeta_j$
has no atom at zero and $N_j^*$ has none at $\alpha_j$. Both
$\zeta_j$ vanish. This contradicts (6) and proves (4).

If both complete patterns agreed then the auxiliary densities for
the second wave would also coincide. The corresponding central
corrections at $p_n$ would be equal, contradicting (4). This part
needs no smallness assumption on $T$.

## 4. Propagation to the measured far field

Let $D=\mathcal D_g(p)$ and let $v$ be the difference of the two
outgoing central contributions at the second incidence, each with
its own actual local input. The two inputs differ by $Tv$. Thus

$$
                      v=D+S_W T v .
$$

Since the central operators are uniformly bounded, $\|T\|\to0$
gives $v=D+o(\|D\|_Y)$. The total difference on the reference
circle is $v+Tv$. By (4) and (9), along any subsequence we may
pass to a further one on which $D/\|D\|_Y$ converges in $Y$ to a
unit outgoing pair $v_*$. Indeed $\sigma/\|D\|_Y$ stays bounded,
the normalized error from (7) is precompact, and the remaining
bounded part lies in a fixed finite-dimensional space. Hence
$(v+Tv)/\|D\|_Y$ converges to that same pair in Cauchy norm by the
interior derivative estimate on $X$.

For the full difference field $U$, Green's identity from the
reference circle out to infinity gives

$$
 \|F(\cdot,d(\alpha_n))\|_{L^2(S^1)}^2
     =\Im\int_{\partial B_{r_0}}\overline U\,\partial_r U\,ds.
 \tag{12}
$$

There is zero trace on the common obstacle $A$, and the outgoing
normalization is $r^{-1/2}e^{ir}F$ at frequency one. After division
by $\|D\|_Y^2$ the right side tends to the outward flux of $v_*$,
which is strictly positive. For example each Fourier coefficient
pair of $v_*$ is a multiple of $(H^{(1)}_{|l|},(H^{(1)}_{|l|})')$
at $r_0$ by passage to the limit. Its contribution is four times
the squared modulus of this multiple by the Wronskian. Parseval
applies to the two continuous traces and at least one pair is nonzero.
Together with (4) this proves (5) by contradiction on any subsequence
with vanishing ratio.

## 5. The order of the lower bound is attained

Let $\chi_\eta$ be a smooth even probability density supported in
$[-\eta,\eta]$, obtained by rescaling a fixed density of positive
second moment. Take $M_j$ to have this offset distribution and
$R=\infty$. Then $\sigma$ is asymptotic to a positive constant
times $\eta^2$. Prescribe the two local targets

$$
       p_j^0+P_{\alpha_j}
            -\int P_{\alpha_j+s}\chi_\eta(s)\,ds .
$$

In the targets approximate the positive plane term to $o(\eta^2)$
by a smooth angular average of width $\eta^3$. The total variations
of the smooth densities stay bounded. Use the [disk lemma](two-prescribed-array.md)
to approximate these targets for $V_{d(\alpha_j)}=P_{\alpha_j}+S_A P_{\alpha_j}$
to $o(\eta^2)$ in $X$, with $\|T\|=o(\eta^2)$ and $\sup_e\|V_e\|_X$
bounded. The [one-wave contraction](two-prescribed-finite-receivers.md)
at the reference scalar produces an exact first match, with both
central graphs differing from their circles by $O(\eta^2)$ since
the targets differ from $p^0_j$ by that order. The smaller central
corrections are bounded by the small return estimate, so the actual
$p_j$ satisfy (2) with $u_j=N_j=0$. Local analytic dependence gives
$D=O(\eta^2)$ and (12) gives the corresponding upper bound on the
$L^2$ norm. In fact the observation formula in the same proof gives
the upper bound in the uniform norm since $\sup_e\|V_e\|_X$ is bounded.
Thus for these physical pairs

$$
       \|F(\cdot,d(\alpha_n))\|_{L^2(S^1)}
       \asymp \|F(\cdot,d(\alpha_n))\|_\infty
       \asymp \eta^2 .
$$

**What worked and what remains.** A positive angular error cannot
be absorbed into the same two moving walls for both waves. The
argument uses the sign of a real Fourier sum twice, and conservation
of outward flux controls the measured norm despite the changing array.
For arbitrary complex concentrating weights the nonnegative integrand
is lost. Additional high angular orders whose normalized contributions
are not covered by (2) could also change the conclusion. The proof
does not give a positive lower bound uniform over all shapes and arrays.
