# The sharp tradeoff for the second pattern through exponent four

Fix two distinct incident directions in the plane, possibly opposite, and set $k=1$. Consider the central components of the [circular example of orders 1 and 20](two-prescribed-annulus.md), together with a common array of small sound-soft disks far away. One full complex pattern will match exactly. How small can the other one be for a given sum of squared disk strengths?

Use the setting and notation of [the preparation cost theorem](sharp-cost-of-preparing-two-waves.md). The disks have centers $y$ at mutual distances at least one in $R\le|y|\le 2R$, radii $t_y$ and strengths $\eta_y=\pi/(2\log(1/t_y))$. Let $M$ be an integer with $R^\gamma\le M=o(\sqrt R)$ for a fixed $\gamma>0$, and require $R\max_y\eta_y\to0$. The normalized cost is
$$
                    \mathcal E_R=\frac{2R}{\sqrt3\, M}\sum_y\eta_y^2 .
$$
The obstacles are $A\cup K$ and $A\cup W$ where $A$ is the disk array and the two central radial graphs tend in $C^2$ to circles of radii $a,b$ with $a<b$. Use $j=1,20$ for the first and second incident directions, respectively. Write $F_j$ for the difference of the full far fields, with normalized angular measure. The actual local inputs $p_j$ at $K$, including all returns from the disks, must satisfy
$$
        \max_j \|p_j-p_j^0\|_{C(\overline B_L)}
                        \le \exp(-(1-o(1))M\log M)                 \tag{1}
$$
on the sufficiently large fixed disk used in the cost theorem. Here $p_j^0$ are the two regular circular inputs defined below.

**Theorem.** For every $1\le u\le2$, the least possible limiting cost under (1) and
$$
        F_1=0,\qquad \|F_{20}\|_2\le\exp(-(2u-o(1))M\log M)        \tag{2}
$$
is exactly $2+2u$. More precisely every such sequence has $\liminf\mathcal E_R\ge 2+2u$, and there is a sequence with $\mathcal E_R\to2+2u$ for which (2) holds even in the supremum norm. The construction has strictly convex analytic central walls with $K$ strictly inside $W$. Both obstacles have connected exteriors. Its second pattern difference is nonzero for all sufficiently large $R$.

Thus the leading exponents $2,3,4$ are attainable at costs $4,5,6$, respectively. For $u<2$ a sequence attaining the indicated cost cannot have any subsequence with a strictly larger leading exponent. At cost 6 we do not claim 4 is the largest attainable exponent. The [previous lower bound](sharp-cost-of-preparing-two-waves.md) proves necessity in the theorem and excludes an exact second match even on a subsequence at these costs. We prove attainment. The case $u=1$ already follows from that proof, so take $1<u\le2$.

The main point is that calibrating both signs of both inputs through $uM$ would cost $4u$. We instead calibrate further on just the negative side. The incoming positive orders that remain are allowed to move the central walls. We solve for small negative coefficients compensating those motions. Two real controls at angular order 40, one scalar controlling the mean radii and three Green identities handle the exceptional low orders of the second pattern.

## 1. Local input and output coefficients

Use $H_n=H_n^{(1)}$ and
$$
 \phi_m=J_{|m|}(r)e^{im\theta},\qquad
 \psi_m=H_{|m|}(r)e^{im\theta},\qquad
 Z_j=c_jJ_j+s_jY_j,\qquad
 p_j^0=(c_j+i s_j)\phi_j,\quad w_j^0=-i s_j\psi_j ,
$$
where $c_j,s_j$ are real with $c_j^2+s_j^2=1$ and $Z_j(a)=Z_j(b)=0$. Regular and outgoing coefficients refer to the $\phi_m$ and $\psi_m$ bases, respectively. By [Sections 2 and 5 of the annulus argument](two-prescribed-annulus.md) the following facts hold.

* The only absolute angular orders having a nontrivial radial solution zero at $a,b$ are 1 and 20. Write $q_{j,s}=Z_j'(s)$ for $s=a,b$. The slopes $a q_{j,a}^2/(b q_{j,b}^2)$ differ for the two orders. Also $q_{1,a}/q_{1,b}>0$ and $q_{20,a}/q_{20,b}<0$ by the number of intervening zeros.
* For $p_1$ near $p_1^0$ in the norm $X=C(\overline B_L)$ on regular solutions and a real scalar $g$ near $g_0$ there are analytic walls $K,W$ and a common central outgoing correction $w_1=S_K p_1=S_W p_1$ outside $W$. Here $S_D$ is the outgoing Dirichlet correction for $D$. These maps are real analytic in the input and scalar. Use the outgoing Cauchy norm $Y$ on a fixed circle of radius $r_0$ with $b<r_0<L$. At $p_1=p_1^0$, varying $g$ moves just the two radii, with nonzero inner speed and slope $a q_{1,a}^2/(b q_{1,b}^2)$.
* The map $v=(S_K-S_W)p_{20}$ for the **same local input** at the two central obstacles is real analytic into $Y$ near the reference data. This follows from the moving-wall result and the analytic layer argument used in [Section 2 of the second-pattern estimate](sharp-error-after-calibrating-two-waves.md).

These statements are prior to placing the array. The actual second inputs at the smaller and larger configurations may differ. We account for that at the end.

Set $f_j=p_j-p_j^0$, $g'=g-g_0$ and let $h_a,h_b$ be the **linear** radial displacements at the reference point due to $f_1,g'$. Put
$$
   D_n=H_n(b)/H_n(a),\qquad A_n=J_n(b)-D_n J_n(a),
   \qquad \lambda=a/b,\qquad
   \tau=\max(\|f_1\|_X,\|f_{20}\|_X,|g'|).
$$
For $m\in\mathbb Z$, $n=|m|$, write $(h_s)_q$ for the ordinary Fourier coefficient at $q$. The first-variation equations and the exact second residual are
$$
 \begin{aligned}
  0&=A_n f_{1,m}+q_{1,b}(h_b)_{m-1}
                    -D_n q_{1,a}(h_a)_{m-1},\\
  H_n(b)v_m&=A_n f_{20,m}+q_{20,b}(h_b)_{m-20}
                    -D_n q_{20,a}(h_a)_{m-20}+E_m ,\\
  |E_m|&\le C\tau^2 |H_n(b)/H_n(r_0)|.
 \end{aligned}                                                     \tag{3}
$$
Indeed the first derivative of a correction on each circle has data $-f_j-q_{j,s} e^{ij\theta}h_s$. Separating variables and subtracting gives (3). The first output vanishes identically for this parametrization. The second remainder bound is the quadratic estimate on $r_0$ with coefficient transport. All remainder coefficients are continuous in the data.

Use the relative order $m-j$ in row $j$. The linear displacements at positive order $q$ depend only on $f_{1,1+q}$ and $\overline{f_{1,1-q}}$. This is rotation covariance of the first-wave solution at the invariant scalar $g$, by local uniqueness as in [Section 4 of the second-pattern estimate](sharp-error-after-calibrating-two-waves.md). Equivalently the first equation of (3) at those two orders, conjugating the second, determines the displacement pair whenever both $A_{q+1}$ and $A_{|1-q|}$ are nonzero. Indeed in that case arbitrary independent right sides occur by varying those two input coefficients, so the square matrix must be onto. In particular we can prescribe any displacement pair at $q=40$ by choosing $f_{1,41}$ and $f_{1,-39}$.

The factor $A_n$ is zero precisely for $n=1,20$ by the radial zero characterization. For large $n$ the fixed-radius asymptotics give
$$
 A_n=(1+O(1/n))\frac{(b/2)^n}{n!},\quad
 D_n=(1+O(1/n))\lambda^n,\quad
 |H_n(s)|\asymp(n-1)!(2/s)^n\quad(s=b,r_0).                      \tag{4}
$$

## 2. Which coefficients to adjust

For sufficiently large $M$ set
$$
 N=\left\lfloor M\min\left(u,2-(\log M)^{-1/2}\right)\right\rfloor,\qquad
 I_j=\{j+q:-N\le q\le M\}.                                        \tag{5}
$$
Thus $N/M\to u$, and
$$
                 (2M-N)\log M\ \ge\ M\sqrt{\log M} .              \tag{6}
$$
The inputs in $I_j$ are to be controlled by the array. We allow errors $x_{j,m}=f_{j,m}$ in those controlled orders. The positive relative orders $q>M$ are free. We seek
$$
 \begin{cases}
       v_m=0 & |m-20|\le N,\ m\notin\{-1,1,20\},\\
       \Re(H_{20}(b)v_{20})=0 .
 \end{cases}                                                       \tag{7}
$$
Here $v_{20}$ is a single coefficient of $v$. Section 4 will estimate the three remaining coefficients. In particular we do impose $v_{-20}=0$.

We give a continuous linear solve with **frozen** remainders $E_m$ and frozen free inputs. The solve outputs a new $x$ and $g'$. At a fixed point (3) will then imply (7). The bounds needed for the frozen quantities are
$$
      |f_{j,j+q}|\le C\sqrt M\quad(M<q\le N),\qquad
      |E_m|\le \exp(-2M\log M+C M)\quad (|m-20|\le N).            \tag{8}
$$
Here and below the constants in $O(M)$ in exponents need not coincide.

**Orders through $M$.** Set all $x_{1,1+q}$ for $|q|\le M$ equal to zero except at $q=\pm40$. At the mean displacement choose $g'$ to solve the real equation in (7) with the given $E_{20}$. The derivative coefficient is real and nonzero. Indeed the Wronskian at the order-20 zeros gives
$$
         D_{20}=\frac{a q_{20,a}}{b q_{20,b}}\in\mathbb R .
$$
Thus $q_{20,b}(h_b)_0-D_{20}q_{20,a}(h_a)_0$ is $q_{20,b}$ times the inner speed times the difference of slopes from Section 1 times $g'$. No nonconstant first-input order contributes to the mean by rotation covariance.

Set $(h_a)_{40}=0$ and choose $(h_b)_{-40}=-E_{-20}/q_{20,b}$. Use reality of the graphs for the conjugate coefficient. The first linear equations of (3) realize this choice with $x_{1,41},x_{1,-39}$ as explained above. This solves the equation at $-20$. All other nonconstant displacements through $M$ are zero. For $|m-20|\le M$ with $m\notin\{-20,-1,1,20\}$ solve the second linear equation of (3) for $x_{20,m}$ by division by $A_{|m|}$, setting its right hand side to zero. This also compensates the order 60 term induced by the order 40 change. Set the four remaining second input errors to zero.

**The additional negative orders.** For each $M<q\le N$ use the two positive orders $1+q,20+q$ to solve for $(h_b)_q,\lambda^q(h_a)_q$ in (3), with zero desired right hand sides and the given remainder in the second row. The limiting matrix has rows
$$
             (q_{j,b},-\lambda^j q_{j,a}),\qquad j=1,20.
$$
The two ratios have opposite signs, so the inverses are uniformly bounded. Use the conjugate displacements in the two equations at $1-q,20-q$ to determine $x_{1,1-q},x_{20,20-q}$. The first linear equation at $1+q,1-q$ now holds for the chosen displacements. Its invertibility guarantees these are the actual linear displacements generated by the new first input. All operations use real linear maps on complex coefficients.

**Bounds for the solve.** For a large fixed $C_*$ put $b_n^*=(L/2)^n/n!$ and
$$
                  \Gamma_M=\exp(-M\log M+C_* M).
$$
We use the closed convex set
$$
       |g'|+\sum_{j=1,20}\sum_{m\in I_j} b_{|m|}^*|x_{j,m}|
                        \le\Gamma_M,\qquad
                  \sum_{j=1,20}\sum_{m\in I_j}|x_{j,m}|^2\le1.    \tag{9}
$$
The first bound controls the input perturbation on $\overline B_L$ up to a constant by the Bessel series.

The contribution from the prescribed remainders to each output coefficient of absolute order $n$ is bounded by
$$
                  C n!(2/b)^n \exp(-2M\log M+C M).              \tag{10}
$$
For bounded $n$ this follows from the fixed finite solve, including the scalar. In the other orders the inverses in displacement coordinates are uniformly bounded and $D_{q-j}\lambda^{-q}$ is bounded for fixed $j$. Thus only the division by $A_n$ costs a factorial. After weighting by $b_n^*$ and summing, (10) is $\exp(-2M\log M+O(M))$. Without weights the sum tends to zero faster than every inverse power by (6) since $n\le N+20$.

For the contributions from the free positive coefficients the two displacements in the scaled coordinates are bounded by
$$
                  C\sqrt M\, (b/2)^{q+1}/(q+1)! .
$$
The recovered negative coefficients at $j-q$ are therefore bounded by $C\sqrt M\,q^{-j-1}$ for $j=1,20$. Their combined Euclidean norm is $O(M^{-1})$. Their weighted sum is bounded by $\exp(-M\log M+C_2 M)$ for a fixed $C_2$ depending on the fixed radii and $L$. Taking $C_*>C_2+1$ makes (9) invariant for sufficiently large $M$. In this choice $C_2$ can be taken independent of $C_*$ since the free-input estimate below is uniform on any fixed small neighborhood. The constant in (10) can depend on $C_*$, as its contribution still has the extra factor $\exp(-M\log M+O(M))$ in the weighted bound.

## 3. Producing the inputs by a common physical array

For any set of integer orders $I$, let $\Pi_I$ extract the regular coefficient vector and $\mathcal P_I$ reconstruct the corresponding finite sum. Write $P_j$ for the physical plane wave with the prescribed direction for label $j$. We use the triangular lattice controls of [Sections 4–5 of the cost theorem](sharp-cost-of-preparing-two-waves.md), with $I_j$ in place of the symmetric interval. We detail why the change is valid.

For complex controls $z_j$ supported on $I_j$ of Euclidean norm at most $\sqrt M$, choose trigonometric polynomials $b_j(\theta)$ supported on $I_j$ with
$$
         -i\kappa(-i)^{|m|} b_{jm}=(p_j^0-P_j)_m+z_{jm},
         \qquad \kappa=\sqrt{2/\pi}\,e^{-i\pi/4}.
$$
Use formula (12) of the cost theorem with these polynomials, the same fixed nonnegative radial cutoff $W_0$ of integral one on $(1,2)$, and nonnegative angular polynomial $P$ of first Fourier coefficient 1. The norm, derivative and sampling estimates still hold since there are $O(M)$ orders of size $\le 3M$. No symmetry of the support was used to take the coefficient at $-1$ of the real modulation $|b_j|P(\theta-\arg b_j)$. Equation (4) and the sum estimate (14) of that theorem therefore give, uniformly for bounded outgoing $w_j$,
$$
       \Pi_{I_j}\big(P_j+S_A(P_j+w_j)-p_j^0\big)=z_j+o(\sqrt M).
                                                                    \tag{11}
$$
They also give an $O(\sqrt M)$ coefficient vector bound for the radiation through $|m|\le3M$, using just the kernel matrix norm in Section 1 there. Equation (5) there bounds the actual regular fields on $B_{R/2}$ by $C(1+\sqrt M)$ and bounds the map $w\mapsto S_Aw$ there by $C\sqrt{M/R}$ times the outgoing norm.

For $\|z_j\|_2=o(\sqrt M)$ the cost calculation (16) of that proof now yields
$$
   \mathcal E_R=
      \left(\frac{1+u}{2}+o(1)\right)
      \left(\int_1^2 W_0^2\right)
      \left(\int_0^{2\pi}P^2\frac{d\theta}{2\pi}\right)+o(1).      \tag{12}
$$
Indeed the sum of the squared norms of the two $b_j$ divided by $M$ tends to $2(1+u)/|\kappa|^2$, because $|I_j|/M\to1+u$. A shifted consecutive sum has the same modulus as the corresponding geometric sum starting at order zero. Thus its contribution away from its own fixed incoming direction stays bounded, and the cross term vanishes after normalization as before.

For every pair of disk control vectors and every $(x,g')$ in (9), prescribe $g=g_0+g'$ and solve
$$
 \begin{aligned}
 p_j&=p_j^0+\sum_{m\in I_j}x_{j,m}\phi_m+
            (1-\mathcal P_{I_j})\big(P_j+S_A(P_j+w_j)\big),\\
 w_1&=w_1(p_1,g),\qquad w_{20}=S_{K(p_1,g)}p_{20}.
 \end{aligned}                                                     \tag{13}
$$
First solve for $p_1$ using the common first correction, then for $p_{20}$. Since omitted indices have $|m|\ge M-20$, the tail estimate in Section 5 of the cost theorem gives norm $\le\exp(-M\log M+C_3 M)$ in $X$ for the omitted part of these bounded-input fields. For instance through $4M$ one may use the regular coefficient bound obtained on a circle of radius between $R/4$ and $R/2$, then sum the fixed-disk Bessel series. Above $4M$ use radius $\sqrt{4M}$ in that proof. The same bound holds for the linear tail operator applied to $S_Aw$ for $\|w\|_Y\le1$. The locally Lipschitz central maps thus give contractions on fixed small balls, as in that proof. Choose $C_*$ also larger than $C_3+1$. The solutions are continuous in all the controls and give $\tau\le C\Gamma_M$. This proves the remainder bound in (8) by (3)–(4), while the positive free coefficients satisfy (8) by the matrix bound following (11).

Define a map on the product of (9) and the two disk control balls. For $(x,g')$ use the output of Section 2 with these frozen free coefficients and remainder values. For the new disk controls use
$$
              x_j-\big(\Pi_{I_j}(P_j+S_A(P_j+w_j)-p_j^0)-z_j\big),
$$
where $x_j$ is the current controlled input error vector. The maps are continuous. By (9) and (11) the new disk controls have size $o(\sqrt M)$ uniformly. The other outputs obey (9) by Section 2. Brouwer's theorem gives a fixed point for large $M$.

At that point (13) gives the physical inputs including the full disk response, since now the actual coefficients on $I_j$ agree with the ones prescribed there. The first common outgoing wave works with the same disk response outside either central component, so $F_1=0$. Also (7) holds for the exact central difference $v$. We have (1), the cost in (12), and strictly convex nested central walls by $C^2$ convergence and the fixed radial gap. The disk radii tend uniformly to zero, so the exteriors of these finite disjoint configurations are connected.

## 4. The remaining three coefficients and the measured field

Write $J=\{m: |m-20|>N\}$ and put $w^K=S_Kp_{20}$, $w^W=S_Wp_{20}$, so $v=w^K-w^W$. All outgoing fields in this section have uniformly bounded $Y$ norm. We claim
$$
 \begin{aligned}
        \|(v_m)_{m\in J}\|_2
                 &\le \exp(-2N\log M+O(M)),\\
        \sum_{m\in J}|p_{j,\pm m} v_m|
                 &\le \exp(-2N\log M+O(M)),\qquad j=1,20.
 \end{aligned}                                                     \tag{14}
$$
The second estimate is needed because a local regular solution need not have a square summable coefficient sequence.

In fact the physical inputs in (13) are bounded by $C(1+\sqrt M)$ on $B_{R/2}$. As in the tail bound for (13),
$$
          \sum_{|m|\ge N-22}|p_{j,m}|\,\|\phi_m\|_X
                    \le \exp(-N\log M+O(M)).
$$
Through $4M$ the coefficients are at most $C\sqrt R(1+\sqrt M)$ by (6) of the cost theorem, choosing for each order a radius in $[R/4,R/2]$ where the leading cosine in $J_n$ has modulus one. For $n>4M$ the alternating series gives $J_n(\sqrt{4M})\ge(3/4)(\sqrt{4M}/2)^n/n!$. The sum in that range is bounded by $C(1+\sqrt M)(L/\sqrt{4M})^{4M}$, sufficient since $N\le 2M$.

For $m\in J$ the linear part of $v_m$ uses only $f_{20,m}$ and the first input orders $1\pm(m-20)$ by (3) and rotation covariance. All these orders are in the preceding tails. Thus restricting both inputs to these tails and putting $g'=0$ leaves **the entire linear part on $J$** unchanged. The derivative into $Y$ is bounded. Its error in $Y$ is $O(\tau^2)$ with $\tau\le C\Gamma_M$. This proves
$$
        |H_{|m|}(r_0)v_m|\le \exp(-N\log M+O(M))\quad(m\in J).
$$
The $\ell^2$ norm of the inverse Hankel factors on $J$ is bounded by the same expression by (4). This gives the first part of (14). For the second use the input bound on $|p_{j,\pm m} J_{|m|}(L)|$ and the summable estimate
$$
      |J_n(L)H_n(r_0)|^{-1}\le C n(r_0/L)^n
$$
for large $n$. Products with the conjugated input coefficients satisfy the same estimates. Sums of products with any of the three outgoing waves are also bounded by the right hand side of (14) by Cauchy–Schwarz.

We now use the exact identities
$$
 \begin{aligned}
  \sum_m p_{1,-m}v_m&=0,\\
  \sum_m(\overline{p_{1,m}}+2\overline{w_{1,m}})v_m&=0,\\
  \Re\sum_m(\overline{p_{20,m}}+\overline{w^K_m}
                                     +\overline{w^W_m})v_m&=0 .
 \end{aligned}                                                     \tag{15}
$$
To prove them apply the bilinear Green identity on $B_{r_0}\setminus\overline D$ to $p_1+w_1$ and $p_{20}+w^D$ for $D=K,W$. The inner traces vanish. Subtract the outer integrals. Two outgoing terms give zero by the radial Wronskian, and the regular and outgoing pair has Wronskian $J_n H_n'-J_n'H_n=2i/(\pi r)$ independent of $n$. This gives the first row. Conjugate the first field and use $\overline H_n=2J_n-H_n$ to get the second. Finally pair the second total field with its own conjugate. This gives
$$
          \sum_m\big(\Re(\overline{p_{20,m}} w_m^D)+|w_m^D|^2\big)=0.
$$
Subtracting for the two obstacles gives the third row. The Wronskians may first be evaluated on finite angular truncations on $r_0$ and then passed to the limit by smooth convergence there. These identities compare solutions with the same local inputs even before accounting for the change in the array response.

By (7) only $v_{-1},v_1$ and $v_{20}=it/H_{20}(b)$, $t$ real, remain outside $J$. Regard (15) as five real equations for these five real unknowns. At the limiting inputs and outgoing corrections, the left sides restricted to those unknowns are
$$
    (c_1+i s_1)v_{-1},\qquad
    (c_1+i s_1)v_1,\qquad
    \Re\left((c_{20}+i s_{20})\frac{it}{H_{20}(b)}\right)=t/d ,
$$
where $(J_{20}(b),Y_{20}(b))=d(-s_{20},c_{20})$ with $d\ne0$. The last equality uses $H_{20}(b)=id(c_{20}+i s_{20})$. Hence the limiting matrix is invertible. The finitely many entries converge by (1) and continuity of the outgoing corrections. Moving the terms on $J$ to the right and applying (14) therefore gives
$$
                  \|(v_m)_m\|_2\le \exp(-2N\log M+O(M)).
$$

For the actual second measurement use (8) of [the second-pattern estimate](sharp-error-after-calibrating-two-waves.md), valid in the present range of $M$ by Section 3 of the cost theorem. Including all feedback, this gives
$$
       \|F_{20}\|_\infty\le C R^2\|(v_m)_m\|_2
             +\exp(-4M\log M+O(M))\le \exp(-2N\log M+O(M)).
$$
Since $N/M\to u$ this proves (2).

Finally use successive fixed choices of $W_0,P$ as in the cost theorem with $\int W_0^2\to1$ and $\int P^2\,d\theta/(2\pi)\to4$. For choice $l$ take a threshold in $R$ above which the cost differs from the limiting expression in (12) by at most $1/l$, $R\max_y\eta_y$ and both graph distances are below $1/l$, and the two exponents in (1)–(2) lose at most $1/l$ on the $M\log M$ scale. Use increasing thresholds with the corresponding fixed choice up to the next threshold. This gives the asserted cost $2+2u$ and completes the proof.

**What worked and what remains.** The positive orders above $M$ need no direct calibration. Their effects can be compensated by negative input coefficients whose combined norm tends to zero. The three identities in (15) then control every coefficient omitted in (7). The loss in (6) is important. A quadratic error of size $\exp(-2M\log M+O(M))$ divided by $A_n$ need no longer be small at $n=2M$. The argument yields no exact two-wave match and does not settle how far this compensation can continue beyond exponent four.

The [checks](check_asymmetric_orders.py) test the identities, the low-order system and the additional negative coefficients. The bounds for growing orders are proved above.
