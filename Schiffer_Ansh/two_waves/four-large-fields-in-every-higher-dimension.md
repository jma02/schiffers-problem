# Every real combination must be large in dimensions four and higher

Let $n\ge4$ and let $D,H$ be sound-soft obstacles with $C^2$ boundaries and connected exteriors, with $\overline D\subset H$ in a common ball of radius $R$. Use the center as origin and scale lengths by $R$. Write $B$ for the unit ball, $C=H\setminus\overline D$, $\kappa=kR$, $\alpha=\sqrt{\lambda_5(B)}=j_{n/2,1}$ and $s=\kappa^2-\alpha^2$. Here $j_{\mu,1}$ is the first positive zero of $J_\mu$. Denote by $U_1,U_2$ the smaller obstacle's total fields for two prescribed distinct incident directions in these coordinates.

**Theorem.** If the two full complex far fields match for $D,H$, then for all sufficiently small $s>0$ and every $a,b\in\mathbb C$,
$$
 \left\|\Re\left(a\frac{U_1+U_2}{2}
       +b\frac{U_2-U_1}{i|d_2-d_1|}\right)\right\|_{L^2(C)}
 \ \ge\ (|a|^2+|b|^2)^{1/2}\exp(c_n s^{-1/(n-1)}) .             \tag{1}
$$
The positive constant and range of $s$ depend only on dimension. This raises the [previous lower bound on the third singular value](independent-large-fields-near-the-ball-threshold.md) to a bound on the fourth. For instance **every phase of either original wave** must give a large real field. The coefficients for $\Re(e^{i\beta}U_j)$ are $e^{i\beta}(1,\pm i|d_2-d_1|/2)$. No separation of the directions is needed.

## 1. A sign test for any illumination from a plane

Let $V$ be any two-dimensional vector subspace and let $G(d\cdot\theta)$ denote the complex normal derivative of the unit sound-soft ball for incidence $d$ at frequency $\alpha$, with $\theta\in S^{n-1}$. Let $g$ be a nonzero real combination of the real and imaginary parts of these derivatives with $d\in V$. Allow also derivatives along the unit circle in $V$ with respect to $d$. Let $P$ be any nonzero linear form on $\mathbb R^n$.

**Lemma.** $P(\theta)g(\theta)$ takes both signs.

Assume it is nonnegative. Its integral is positive, since $P\ne0$ almost everywhere and $g$ is continuous and nonzero. Write $d\sigma$ for uniform surface measure of total mass one, and $z=|\operatorname{proj}_V\theta|^2$. Integrating any polynomial $p(z)$ against $P g\,d\sigma$ and dividing by the integral of $P g$ gives a positive normalized functional $M(p)$ on $[0,1]$.

Fix one unit $d\in V$ and set $t=d\cdot\theta$. Reflection and rotation give the identity
$$
   \int P(\theta) G(d\cdot\theta)p(z)\,d\sigma
                    =P(d)\int t G(t)p(z)\,d\sigma.                \tag{2}
$$
Indeed the vector integral with $\theta$ in place of $P(\theta)$ is parallel to $d$ by the reflections preserving $d$ and $V$. The integral on the right is independent of the choice of unit $d\in V$. Differentiating (2) along the circle keeps exactly this same integral, with the corresponding derivative of $P(d)$ in front. Thus with
$$
      W(p)=\frac{\int t G(t)p(z)\,d\sigma}{\int t G(t)\,d\sigma}
$$
we have $M(p)=\ell(W(p))$ for a single real-linear functional $\ell:\mathbb C\to\mathbb R$ with $\ell(1)=1$. This follows by summing the real projections in (2), then absorbing the denominator of $W$ into the real-linear functional. That denominator is nonzero by the degree-one coefficient below. We will show that no such $\ell$ can be positive on all these tests.

## 2. Computing the moments

Use $\mu=n/2$, $\nu=\mu-1$, and $H_l=H^{(1)}_l(\alpha)$ in the calculations below. Let $P_l(t)=C_l^\nu(t)/C_l^\nu(1)$ denote the normalized Gegenbauer polynomial. The [ball expansion, equation (4)](independent-large-fields-near-the-ball-threshold.md) gives
$$
       \frac{\int P_{2j+1}(t)G(t)\,d\sigma}
            {\int tG(t)\,d\sigma}
                     =(-1)^j\frac{H_\mu}{H_{\mu+2j}} .             \tag{3}
$$
In fact $\int P_l^2\,d\sigma=1/N_l$, where $N_l=(l+\nu)C_l^\nu(1)/\nu$ is the dimension of the spherical harmonics of degree $l$. This follows by writing the kernel of orthogonal projection on that degree as $N_l P_l(d\cdot\theta)$ by rotation invariance and its trace, then squaring the projection. The dimension formula follows by subtracting the dimensions of homogeneous polynomials of degrees $l$ and $l-2$. These factors cancel the degree-dependent real prefactor in the ball expansion, and $P_1=t$.

At fixed $t$, the remaining coordinates are uniform on the sphere of radius $\sqrt{1-t^2}$ in dimension $n-1$. The squared length in the $n-2$ directions perpendicular to $V$ is $1-z$. Spherical integration therefore gives
$$
    \operatorname{avg}((1-z)^j\mid t)
       = (1-t^2)^j\prod_{i=0}^{j-1}\frac{n-2+2i}{n-1+2i}.          \tag{4}
$$
For example this follows by integrating $(1-u^2)^j$ with weight $(1-u^2)^{(n-4)/2}$ in the remaining unit coordinate $u$ in $V$. The recurrence
$$
        tP_l=\frac{(l+n-2)P_{l+1}+lP_{l-1}}{2l+n-2}                \tag{5}
$$
(with the second term omitted at $l=0$) expands $t(1-t^2)^j$ for use in (3). It follows directly by differentiating the generating function of the Gegenbauer polynomials.

Put $R_2=H_{\mu+2}/H_\mu$, $R_4=H_{\mu+4}/H_\mu$, $x=\ell(1/R_2)$, $y=\ell(1/R_4)$, and $m=M(z)$. Equations (3)–(5) give
$$
     m=\frac{4-(n-2)x}{n+2},\qquad
 M(z^2)=\frac{n(n-2)y+12(n+4)m-24}{(n+4)(n+6)} .                 \tag{6}
$$
Since $m\ge0$ and $M(z^2)\ge m^2$ by testing the square $(z-m)^2$, necessarily
$$
           x\le\frac4{n-2},\qquad
           y\ge-\frac{12}{(n+6)(n-2)} .                           \tag{7}
$$
For the second bound minimize $(n+4)(n+6)m^2-12(n+4)m+24$.

## 3. Finite interval checks and a uniform bound

For $4\le n\le199$ the [interval calculation](check_linear_pressure_moments.py) evaluates (3)–(5) only through $j=4$ in dimension four and $j=2$ otherwise. In every case $\Im W(z)<0$. Thus the value of $M(p)$ for a real polynomial is the affine function
$$
   \Re W(p)+\frac{\Im W(p)}{\Im W(z)}(m-\Re W(z)).
$$
For $5\le n\le199$ the resulting quadratic $M(z^2)-m^2$ is strictly below $-1/100$ throughout $m\ge0$, by taking its maximum at zero or the vertex. In dimension four the affine function for $(15-56z+50z^2)^2$ is less than $-5$ at $m=0$ and less than $-1$ at $m=1$. Both tests contradict positivity.

For clarity, the script brackets the first zero by scanning from $\mu$ in unit steps followed by bisection, with every sign certified. There is no zero through $\mu$ since the Bessel equation in divergence form gives $(rJ_\mu')'=(\mu^2/r-r)J_\mu$ and the regular solution starts positive and increasing. Two consecutive zeros are at least $\pi$ apart by the Dirichlet interval inequality applied to $\sqrt r J_\mu(r)$, which solves
$$
       v''+q(r)v=0,\qquad q(r)=1-(\mu^2-1/4)/r^2\le1.
$$
No scan step can skip a pair of zeros.

For $n\ge200$, so $\mu\ge100$, we give a direct estimate. First
$$
                         \mu<\alpha<7\mu/5 .
$$
On $[6\mu/5,7\mu/5]$ we have $q\ge11/36$ and the interval has length at least twenty. A positive solution on the closed interval is impossible by testing against the first positive Dirichlet sine, whose eigenvalue is at most $\pi^2/400<11/36$. This proves the upper bound, also if the first zero occurred earlier.

The [Hankel recurrences](https://dlmf.nist.gov/10.6#i) give
$$
 R_4=cR_2-d_0,\quad d_0=\frac{\mu+3}{\mu+1},\quad
 c=\frac{4(\mu+2)(\mu+3)}{\alpha^2}-1-d_0 .
$$
The bounds just proved imply $1<d_0\le1.05$ and $0<c<2.21$. For the lower bound use $4/(7/5)^2>2$ and $2(1+2/\mu)(1+3/\mu)>1+d_0$.

We need only a coarse estimate on $R_2$. Set $\psi(r)=\sqrt r H^{(1)}_\mu(r)$ and $w=\psi'(\alpha)/\psi(\alpha)$. The energy $|\psi'|^2+q|\psi|^2$ has derivative $q'|\psi|^2\ge0$ and tends to $4/\pi$ by the [outgoing asymptotics and their derivatives](https://dlmf.nist.gov/10.17). More precisely its two terms each tend to $2/\pi$. Also $\Im(\overline\psi\psi')=2/\pi$ by the [Wronskian](https://dlmf.nist.gov/10.5). Since $q(\alpha)>0$, division by $|\psi(\alpha)|^2$ gives
$$
                 |w|^2\le 2\Im w,\qquad |w-i|\le1 .
$$
Using $H_{\mu+1}/H_\mu=(\mu+1/2)/\alpha-w$ now gives
$$
 R_2=A-B_0 w,\quad
 A=\frac{2(\mu+1)(\mu+1/2)}{\alpha^2}-1,\quad
 B_0=\frac{2(\mu+1)}\alpha .
$$
Here $|A|\le1.04$ and $B_0\le2.02$. Consequently
$$
          |R_2|\le \sqrt{1.04^2+2.02^2}+2.02<4.3,\qquad
          |R_4|< 2.21\cdot4.3+1.05<10.6 .
$$

Finally conjugate $R_4=cR_2-d_0$ and apply $\ell$. Since $|R_j|^2/R_j=\overline{R_j}$, (7) implies
$$
  1< d_0=c|R_2|^2 x-|R_4|^2 y
     \ \le\ \frac{4\cdot2.21\cdot4.3^2}{198}
                +\frac{12\cdot10.6^2}{206\cdot198}<0.86 .
$$
This contradiction finishes the sign lemma. $\square$

## 4. Application to the nested pair

If (1) failed, take a sequence of matches with $s\downarrow0$ and unit coefficient vectors such that the left side $M_s$ satisfies $s^{1/(n-1)}\log_+ M_s\to0$. For small $s$ the gap is connected. Indeed every component fills the ball in measure along such a sequence by [Section 1 of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md), which excludes two disjoint components. The real fields in (1) are nonzero on the gap by [independence for the two directions](two-prescribed-eigenspaces.md).

Apply [Sections 2–3 of the interior estimates](independent-large-fields-near-the-ball-threshold.md). In dimension $n\ge4$ **all four** real fields, after unit normalization in the gap, lie within $O(\sqrt s)$ in $H^1_0(B)$ of the ball eigenspace at $\alpha^2$. This follows there from adding the ground mode of $C$ and removing the single lower ball mode. The projected normalized fields for our sequence thus converge along a subsequence to a unit ball eigenfunction with nonzero linear outward derivative $P$. For the original unit coefficient vectors, the exterior boundary integrals converge as in equation (9) of those estimates to the ball pressure $g$. The limiting incident directions lie in some two-plane $V$, chosen to include the limiting chord direction in case of coincidence. Thus $g$ has the form in the lemma and is nonzero by the coefficient injectivity in Section 1 of the same estimates.

By the lemma we can fix a patch on which $g>0$ and $P<0$, reversing both signs if necessary. The negative part of the unnormalized real field has a fixed positive lower bound in local $L^2$ by the boundary integral test in equation (11) of the interior estimates. The normalized field differs by $O(\sqrt s)$ in $H^1$ from a ball mode positive in the inward collar, bounded below there by a fixed multiple of the distance to the sphere. The Hardy and ring estimates in Section 3 thus bound that same local norm above by $C_1 M_s\exp(-c_1 s^{-1/(n-1)})$, a contradiction. This proves (1). $\square$

**What worked.** Tests depending only on the squared projection onto the incident plane combine all phases and directions into one real-linear functional. Two moments suffice from dimension five onward. In dimension four the variance test alone leaves an interval of possible means, which the square of a quadratic eliminates.

**Limit.** The estimate is a necessary condition near a specific frequency for strictly nested obstacles. It does not give an upper bound on the four fields, and the argument uses agreement of the derivatives on the whole outer wall. No general exclusion of matching obstacles follows yet.
