# A disk where an angular boundary test excludes every solid inside the guard

Let the sound-soft obstacle be the closed disk of radius $R=35/8$, at $k=1$ with incident $e^{ix_1}$. Take the concentric open testing disk $Q$ of radius $r=59/16$. The ordinary two real quadratures give a defect matrix of negative index one. The guard has one Dirichlet eigenvalue below one, so that test alone allows a single buried candidate. Both a sign split and a real analytic third angular profile give negative index at least two. Either excludes **every** matching obstacle compactly contained in $Q$, including disconnected obstacles. The actual obstacle has three Dirichlet eigenvalues below one. The same measured far field and the same testing circle give different conclusions depending on which boundary functions are used. [General boundary test](angular-boundary-tests-for-the-buried-list.md)

The normalized total field also stays above $1/64$ in modulus on the whole annulus between the two circles. This confines every strictly buried candidate to $Q$ and excludes all of them by the same guard test.

Run `python scratchpad/disk-guard-angular-inertia.py` from the repository root. The certificate uses Python, NumPy, mpmath interval arithmetic and the GNU MPFR shared library. All matrices below are divided by $2\pi r$. [Certificate](disk-guard-angular-inertia.py) · [GNU MPFR rounding modes](https://www.mpfr.org/mpfr-current/mpfr.html#Rounding)

## Boundary data and inertia

Write $U=u+iv$ and $P=p+iq=\partial_r U$ on the guard. The measured exterior solution extends to $0<|x|<R$. Its complex cosine expansion on the guard is $a_0+2\sum_{m\ge1}a_m\cos(m\phi)$, where

$$
 a_m=i^m\left(J_m(r)-\frac{J_m(R)}{H_m^{(1)}(R)}H_m^{(1)}(r)\right).
$$

The coefficients $b_m$ of $P$ are the radial derivatives of this expression. Write $\mu_m=J_m'(r)/J_m(r)$ for the regular interior Dirichlet-to-Neumann multiplier. Angular brackets below mean averaging in $\phi$. For real even boundary traces $s_1,s_2$, the normalized interior pairing is $\sum_{m\ge0}(1+\mathbf1_{m>0})\mu_m\langle s_1\cos(m\phi)\rangle\langle s_2\cos(m\phi)\rangle$.

For a putative matching solid inside $Q$, extend its total field by zero through the solid. On the testing circle its Cauchy data are $(U,P)$ by exterior agreement. Form each native test described below and subtract the regular interior Helmholtz solution with the same guard trace. The difference belongs to $H^1_0(Q)$. Green's identity makes its shifted Dirichlet form equal to the native shifted form minus the interior boundary pairing. A negative-definite compression of dimension two therefore contradicts $N_Q^<(1)=1$.

Use either $(u,v+|u|)$ or $(u,v+z)$, where $z=\rho f(\theta)$, $U=\rho e^{i\theta}$ and $f=1+\sqrt{2/3}\cos(2\theta)$. In the first case the normalized native shifted form has entries

$$
 \langle up\rangle,\quad \langle uq+|u|p\rangle,\quad
 \langle vq+2|u|q+up\rangle.
$$

The last identity uses $|\nabla |u||^2=|\nabla u|^2$ almost everywhere. In the analytic case the first two entries are $\langle up\rangle,\langle uq+zp\rangle$. The last is

$$
 \left\langle vq+2zq+\Re(\overline UP) f^2+\Im(\overline UP)B\right\rangle,
 \qquad B=-\sqrt{2/3}\sin(2\theta)-\tfrac5{12}\sin(4\theta).
$$

Here $B'=f'^2-f^2$. The amplitude identity gives the radial term and an interior term $\int B'(\theta)\rho^2|\nabla\theta|^2$. Current conservation gives precisely the displayed boundary flux for the latter. A cutoff at $\rho<\epsilon$, equal to one above $2\epsilon$, bounds the error by a constant times $\int_{0<\rho<2\epsilon}|\nabla U|^2$. This tends to zero and the boundary terms vanish at $U=0$.

Subtract just the interior multipliers $m=0,1,2,3$ to obtain a matrix upper bound. Every higher multiplier is positive because the radial shifted energy for degree $m\ge4$ has potential $m^2/s^2-1>0$ on $0<s<r$. The following are outward decimal bounds for the entries of this upper matrix.

| Channels | First diagonal | Off diagonal | Second diagonal |
| --- | --- | --- | --- |
| $u,\ v+\lvert u\rvert$ | $(-0.240,-0.229)$ | $(0.0018,0.0177)$ | $(-0.474,-0.448)$ |
| $u,\ v+z$ | $(-0.240,-0.229)$ | $(-0.152,-0.104)$ | $(-0.881,-0.579)$ |

Both determinants are strictly positive even at the worst endpoints. For the ordinary $v$ channel, the full defect is in $(0.16718527,0.16718528)$. With the negative ordinary $u$ entry this proves that the original two-phase negative index is exactly one.

## Verification of the infinite sums and integrals

The program uses directed MPFR Bessel values at 160 bits and interval arithmetic for modes through $L=24$. Both radii are dyadic. For $m>L$ put $A=R^2/(2r)$. The Bessel series and adjacent-order recurrences give the following majorants. [NIST DLMF, Bessel series](https://dlmf.nist.gov/10.2.E2) · [NIST DLMF, recurrences](https://dlmf.nist.gov/10.6)

$$
 |a_m|\le 2A^m/m!,\qquad |b_m|\le3(2+m/r)A^m/m!.
$$

Indeed $0<J_m(x)\le(x/2)^m/m!$ on $[r,R]$ by its alternating series. At both endpoints the computation verifies $Y_{24}<Y_{23}<-1$. The three-term recurrence propagates this for all subsequent adjacent orders. In between endpoints $\sqrt{x}Y_m$ solves $w''=((m^2-1/4)/x^2-1)w$ with positive coefficient, so it has negative sign throughout. The identities $(x^m J_m)'=x^mJ_{m-1}$ and $(x^mY_m)'=x^mY_{m-1}$ now imply $|H_m^{(1)}(r)/H_m^{(1)}(R)|\le(R/r)^m$. At $r$, $|H_{m-1}^{(1)}|<2|H_m^{(1)}|$ by the endpoint inequalities and $|J_{m-1}|<1$. Applying the derivative recurrence gives the asserted derivative bound. The sum of $6m(2+m/r)A^m/m!$ for $m\ge25$ is below $10^{-9}$, with term ratio below $1/8$. It bounds all four uniform Fourier tails for the fields and their first angular derivatives. The ordinary $v$-channel interior tail is bounded using $0<\mu_m\le m/r$ for $m\ge25$. Indeed the degree-$m$ interior solution minimizes a coercive shifted radial energy, and the trial $(s/r)^m$ has zero-frequency energy $m/r$ in the same boundary normalization.

The absolute Fourier coefficient sums, including that tail, give $|u|,|v|<3$, $|p|,|q|<5$, $|u'|,|v'|<10$ and $|p'|,|q'|<16$, with primes now denoting angular differentiation. The point samples use $N=65536$ equal angular cells. Each sampled cosine is evaluated by MPFR and converted to binary64 once. Since the input angle is within $2^{-150}$ of its exact value, the cosine error including conversion is below $3\cdot10^{-16}$. Each retained real Fourier coefficient is within $10^{-13}$ of the binary64 value used. The omitted tail, these coefficient errors and 25 rounded additions give error below $2\cdot10^{-9}$ per physical sample. For any integrand of Lipschitz constant $D$, replacing the average on each midpoint cell by its sampled value costs at most $2D/N$. The program also adds $10^{-5}$ to every interval radius for sampling and floating-point errors. All sampled integrands are bounded by 200. Even sequential summation of $N$ binary64 values contributes less than $200N 2^{-52}$ after averaging.

For the sign split the basic trace-times-normal products have Lipschitz bound $10\cdot5+3\cdot16=98$. For the analytic profile the homogeneous function $\rho f(\theta)$ on the complex plane has Lipschitz constant at most $\sup(|f|+|f'|)<4$. Thus $|z|\le10$, $|z'|\le60$. To bound its native diagonal write the last two terms as the scalar product of $P$ with $\rho A(\theta)$, where $A=e^{i\theta}(f^2+iB)$. One has $|A|\le6$, $|A'|\le18$. The homogeneous extension is therefore $24$-Lipschitz, including at the origin. Using $|U|<5, |U'|<15, |P|<8, |P'|<23$ gives a bound $24\cdot15\cdot8+30\cdot23=3570$ for the angular derivative of that scalar product. Adding the other diagonal terms gives the program's bound 4600. The input sample errors in these terms are below $2\cdot10^{-6}$ in total by the same homogeneous Lipschitz bounds. The computed sample amplitude exceeds $0.01$ everywhere, so the explicit binary64 divisions used to evaluate $\cos(2\theta),\sin(2\theta)$ incur negligible error within the $10^{-5}$ allowance.

Finally $J_m$ is positive on $(0,R]$ for $m\ge4$ by its alternating series. The verified signs $J_3(R),J_2(R)>0$, together with $(J_m/x^m)'=-J_{m+1}/x^m$, give the same positivity for orders three and two. This identity and the checked opposite signs $J_1(r)>0>J_1(R)$ place its only zero below $R$ strictly above $r$. Since $J_0'=-J_1$ and $J_0(r),J_0(R)<0$, there is precisely one order-zero root below $r$ and no additional one up to $R$. Counting both degree-one harmonics gives the claimed indices $N_Q^<(1)=1$ and $N_{B_R}^<(1)=3$.

## Clearance through the whole annulus

The same certificate proves

$$
 \inf_{r\le s\le R,\;\phi\in S^1} |G(s,\phi)|>1/64,\qquad
 G(s,\phi)=\frac{U(s,\phi)}{R-s},\quad G(R,\phi)=-\partial_s U(R,\phi).
$$

This closes the localization step. For a hypothetical matching solid $K\Subset B_R$, choose a material point $x$ of maximum radius. The open ray from $x$ radially outwards is free of $K$. If $|x|\ge r$, exterior equality continues along that ray to $x$, where $U_K$ has zero trace. The annular estimate gives $U(x)\ne0$. Thus $K\Subset B_r$, where the preceding guard tests already exclude it. The argument includes disconnected $K$. This verifies the combination of the angular test and the clearance argument on one exact example. An independent theorem in the archive already covers the disk against arbitrary admissible rivals. [Uniqueness near algebraic disks and ellipses](bounded-degree-hausdorff-near-ellipses.md)

For the annular estimate, denote the preceding $m$th radial coefficient at radius $s$ by $a_m(s)$, and put $x=\log(R/s)$, $Z_m(x)=a_m(Re^{-x})$, $x_0=\log(R/r)$. The Bessel equation and Wronskian give

$$
 Z_m''=(m^2-s^2)Z_m,\quad Z_m(0)=0,\qquad
 |Z_m'(0)|=d_m=\frac{2}{\pi|H_m^{(1)}(R)|}.
$$

Writing $\gamma_m=\max(m,R)$, one has $|m^2-s^2|\le\gamma_m^2$. Iterating the radial Volterra equation bounds $|Z_m(x)|$ by $d_m\sinh(\gamma_m x)/\gamma_m$ and $|Z_m'(x)|$ by $d_m\cosh(\gamma_m x)$. Since $G$ is the negative average of $U_s$ along the remaining segment to the wall, $|G_\phi|\le\sup|U_{s\phi}|$ and $|G_s|\le\frac12\sup|U_{ss}|$. With $D_m=1+\mathbf1_{m>0}$ this gives

$$
 |G_\phi|\le\sum_m D_m\frac{m d_m}r\cosh(\gamma_m x_0)<21,
 \qquad
 |G_s|\le\sum_m D_m\frac{d_m}{2r^2}
      [\gamma_m\sinh(\gamma_m x_0)+\cosh(\gamma_m x_0)]<4.
$$

The program verifies both numerical upper bounds. For orders above 24, the already established derivative estimate at $R$ bounds $d_m$ by $3R(2+m/R)(R/2)^m/m!$. Thus $12m(2+m/r)A^m/m!$ majorizes each tail summand in both displayed inequalities and also the tail summand for $G$ itself. Its sum is below $2\cdot10^{-9}$. [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2)

On 512 radial midpoint cells and 16,384 equally spaced angles, directed MPFR Bessel values and the preceding cosine table evaluate the retained coefficients of $G$. The radial midpoints are all dyadic, and the program encloses every multiplicity-weighted Fourier coefficient to within $10^{-12}$ of its binary64 sample. Each coordinate's coefficient absolute sum stays below 10. The uniform modulus error from the truncated tail, 25-term sums, cosine values and final norm is therefore below $10^{-7}$. The observed grid minimum exceeds $0.02322265$. Subtracting $10^{-7}+4(R-r)/(2\cdot512)+21\pi/16384$ gives a continuous lower bound greater than $0.0165103$. This includes both closed radial endpoints.
