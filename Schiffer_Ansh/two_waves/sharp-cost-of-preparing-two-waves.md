# A sharp cost for preparing two waves and a strict gap for exact matching

Use two distinct plane waves chosen in advance at $k=1$ in the plane. Opposite directions are allowed. In both obstacles put the same small sound-soft disks in $R\le |y|\le 2R$, with **any** centers at mutual distances at least one. In the middle change one component from $K$ to $W$, approaching the [circular example of orders 1 and 20](two-prescribed-annulus.md). We compare the strengths of the disks needed to prepare both inputs with those that would be necessary for exact equality of the two complete far fields.

For a disk of radius $t_y$ use the dimensionless strength $\eta_y=\pi/(2\log(1/t_y))$. Write
$$
          D=\frac{2}{\sqrt3},\qquad
          \mathcal E_R=\frac{D R}{M}\sum_y\eta_y^2 .                \tag{1}
$$
Here $D$ is the packing density **in number of centers per unit area** for spacing one. The cost in (1) measures the squared logarithmic strengths. Assume for some fixed $\gamma>0$
$$
            R^\gamma\le M=o(\sqrt R),\qquad
                     R\max_y\eta_y\longrightarrow0 .             \tag{2}
$$
Take $M$ integral and $R\to\infty$. There is no assumption of uniform distribution, common radii, or prescribed angular coverage of the centers.

### Results

Let $d_1,d_2$ be the two directions and write $e_1=d_1$, $e_{20}=d_2$ to label the fields by their target orders. With $\phi_m(x)=J_{|m|}(|x|)e^{im\arg x}$ use the reference data
$$
   Z_j=c_j J_j+s_j Y_j,\quad Z_j(a)=Z_j(b)=0,\quad c_j^2+s_j^2=1,
   \qquad p_j^0=(c_j+i s_j)\phi_j,\qquad j=1,20 ,
$$
from the circular example, $a\simeq19.91$, $b\simeq26.20$. The central graphs converge in $C^2$ to the circles $a,b$, respectively. Let $p_j$ be the plane wave plus all radiation from the common disks for the smaller configuration, **including all returns from the center**. Assume on the sufficiently large fixed disk of the [quadratic comparison](quadratic-obstruction-to-distant-arrays.md), $L>b^2/a$, that
$$
        \max_j\|p_j-p_j^0\|_{C(\overline B_L)}
                      \le \exp(-(1-o(1))M\log M).                 \tag{3}
$$
Write $F_j$ for the difference of the two complex far fields at incidence $e_j$, using normalized angular measure for the observation norm.

**Theorem.**

1. Preparation (3) requires $\liminf\mathcal E_R\ge4$. There exist arrays and strictly nested analytic central walls satisfying (2)–(3) with $\mathcal E_R\to4$ and $F_1=0$ exactly.
2. Exact agreement $F_1=F_{20}=0$ requires $\liminf\mathcal E_R\ge8+c$ for some $c>0$ independent of the disk placements. Thus every family with $\limsup\mathcal E_R\le8$ and (2)–(3) is distinguished by the two prescribed waves for all sufficiently large $R$.
3. If $F_1=0$ and, for a fixed $1<u\le2$,
$$
               \|F_{20}\|_2\le \exp(-(2u-o(1))M\log M),
$$
then $\liminf\mathcal E_R\ge2+2u$. In particular at cost tending to 4 the second pattern cannot decay with a leading exponent greater than 2 on the $M\log M$ scale. The construction in part 1 attains
$$
                   \|F_{20}\|_2=\exp(-(2+o(1))M\log M).
$$

The strict gap in part 2 uses the [extension past twice the prepared order](past-twice-the-prepared-order.md). The bound 8 without the strict improvement follows already from the [quadratic comparison](quadratic-obstruction-to-distant-arrays.md). The construction uses the [first-wave solution at the crossing](two-prescribed-annulus.md). Below we prove the cost bounds and give the new disk controls. The assumptions concern a particular way of trying to build a counterexample. The result imposes no upper bound on the cost of an unrestricted counterexample.

## 1. The coefficient map for arbitrary placements

We may work along a subsequence of bounded cost for the lower bounds. Thus $\|\eta\|_2\le C\sqrt{M/R}$. Constants may depend on this bound and the fixed directions. Set
$$
       \kappa=\sqrt{2/\pi}\,e^{-i\pi/4},\qquad
       r=|y|,\quad \theta_y=\arg y,\quad
       \Theta_j(y)=r+e_j\cdot y .
$$
Write $P_e(x)=e^{i e\cdot x}$, $H_n=H_n^{(1)}$. Denote by $S_A$ the outgoing correction from the array alone. A subscript $m$ on a regular solution means its coefficient of $\phi_m$. For each fixed $B<\infty$ and any outgoing wave $w$ of bounded Cauchy norm on a fixed circle $b<r_0<L$ we claim
$$
 \big(S_A(P_{e_j}+w)\big)_m
      =-i\kappa(-i)^{|m|}
         \sum_y \frac{\eta_y}{\sqrt r} e^{i\Theta_j(y)}e^{-im\theta_y}
                +\varepsilon_{j,m},\qquad
        \|(\varepsilon_{j,m})_{|m|\le BM}\|_2=o(\sqrt M).        \tag{4}
$$
The norm here is the Euclidean coefficient norm, with no averaging. All estimates are uniform under the stated bounds. In particular (4) applies for $w=S_K p_j$ in (3) by uniform boundedness of the central solution operators.

We give the estimates, including why the approximation of $H_n(r)$ is sufficient in this norm. Use [Sections 2–3 of the one-annulus proof](one-annulus-quantitative-matching.md) and [Section 1 of the sharp-error proof](sharp-error-after-calibrating-two-waves.md). On the input balls of radius $1/256$ use the sum of squared supremum norms, followed by a square root, denoted by $\|\cdot\|_{\mathcal H}$. For each local input $v_y$ the disk contributes $-i\eta_y v_y(y)H_0(|x-y|)$ and an error bounded by $C\eta_y^2\|v_y\|_\infty(1+|x-y|)^{-1/2}$ outside the doubled ball. The propagation operator between the balls has norm at most
$$
        C(R\|\eta\|_\infty+R^{3/2}\|\eta\|_\infty^2)=o(1).
$$
For $P_{e_j}$ its value has norm at most $C(R+R^{3/2}\|\eta\|_\infty)\|\eta\|_2$. These bounds use only separation and the annulus. The incident $w$ has norm $O(\sqrt R)$ there. Inverting the interaction equation gives
$$
          \|v\|_{\mathcal H}=O(R),\qquad
          \|v-P_{e_j}\|_{\mathcal H}=O(\sqrt{MR}) .
$$
For $w$ alone, the local input norm is $O(\sqrt R)$. Summing the disk fields on $B_{R/2}$ therefore gives
$$
 \|P_{e_j}+S_A P_{e_j}\|_\infty\le C(1+\sqrt M),\qquad
 \|S_A w\|_\infty\le C\sqrt{M/R}\,\|w\|_Y ,                       \tag{5}
$$
where $Y$ denotes the outgoing Cauchy norm. The sum of disk errors for the combined input has supremum at most $C R^{-1/2}\|\eta\|_\infty\|\eta\|_2 R$ there. For $n\le BM$ one has $\max_{R/4\le r\le R/2}|J_n(r)|\ge c/\sqrt R$ by the large-radius estimate below. Taking a circular Fourier coefficient therefore bounds each error coefficient by $C R\|\eta\|_\infty\|\eta\|_2=o(1)$.

For the leading terms the addition formula gives $H_{|m|}(r)e^{-im\theta_y}$. The map with this matrix, from weights at the centers to the indicated coefficients, has norm $O(\sqrt R)$. Replacing $H_{|m|}(r)$ in this matrix by $\kappa(-i)^{|m|} e^{ir}/\sqrt r$ costs $o(\sqrt R)$ in operator norm. To verify both statements, use
$$
 H_n(r)=\kappa(-i)^n e^{ir}r^{-1/2}
           \left(1+O((n+1)^2/R)\right),\qquad n\le BM+2,          \tag{6}
$$
uniformly on $R/4\le r\le 3R$, from the recurrence proof of (10) in the one-annulus argument. The errors in the first two radial derivatives, after subtracting the corresponding derivatives of the leading function, are $o(R^{-1/2})$ uniformly by $H_n'=nH_n/r-H_{n+1}$ and differentiation once more. For an adjoint sum with coefficient vector of norm one, angular orthogonality on that annulus gives a squared $H^2$ norm $O(R)$ and $o(R)$ for the error. Indeed physical angular derivatives cost factors $|m|/r$, with bounded polar-to-Cartesian coefficients through order two. Local $H^2$ control of point values on disjoint fixed balls proves the two matrix estimates. Consequently replacing $v_y(y)$ by $P_{e_j}(y)$ costs at most $C\sqrt R\,\|\eta\|_\infty\sqrt{MR}=o(\sqrt M)$. The kernel replacement costs $o(\sqrt R)\|\eta\|_2=o(\sqrt M)$. This proves (4).

## 2. A lower bound from the length of an interval of orders

Suppose on a consecutive set $I_M$ of signed orders in $[-BM,BM]$, with $|I_M|/M\to l>0$, both actual inputs satisfy
$$
           \sum_{m\in I_M}|(p_j-p_j^0)_m|^2=o(M).
$$
Then
$$
                            \liminf\mathcal E_R\ge 2l .           \tag{7}
$$
It is enough to treat fixed limiting endpoints of $I_M/M$, by passing to subsequences.

Write $\alpha_j=\arg e_j$, $\delta_j(y)=\theta_y-\alpha_j-\pi$ reduced to $[-\pi,\pi]$, and $G_M(\delta)=\sum_{m\in I_M} e^{-im\delta}$. The incident coefficient is $i^{|m|}e^{-im\alpha_j}$. Multiply by its conjugate, sum the required cancellation over the orders, and take real parts in (4). The two reference targets cost $O(1)$ and the errors $o(M)$ by Cauchy–Schwarz. Thus
$$
    2lM+o(M)=\sum_y\eta_y\big(g_1(y)+g_{20}(y)\big),\qquad
    g_j(y)=r^{-1/2}\Re\big(i\kappa e^{i\Theta_j(y)}
                                           G_M(\delta_j(y))\big).
                                                                    \tag{8}
$$
Because the strengths are nonnegative we can replace each $g_j$ by its positive part for an upper bound. We prove
$$
             \sum_y [g_j(y)]_+^2\le (Dl+o(1)) RM,\qquad
             \sum_y |g_1(y)g_{20}(y)|=o(RM).                     \tag{9}
$$

First recall the local packing bound for a square of side $T$ with unit separation. It contains at most $D(T+1)^2$ points. Repeat its points periodically with period $T+1$ in both directions. The Voronoi cells contain disks of radius $1/2$, and a cell with $n$ sides has area at least $n\tan(\pi/n)/4$. Indeed move its support lines to tangency with the disk and sum the tangent lengths using convexity of the tangent of the half angles. The average number of sides is at most six by the periodic planar graph formula and vertex degree at least three. Equivalently count vertices, edges and faces on a large repeated period torus. Since $n\tan(\pi/n)$ is decreasing and convex for $n\ge3$, the average area is at least $\sqrt3/2$. This proves the bound, also in degenerate diagrams using actual polygon sides.

The elementary estimate $|G_M(\delta)|\le C\min(M,|\delta|^{-1})$ and packing give a contribution $O(RM/S)$ to each squared sum from $|\delta_j|>S/M$ for fixed $S\ge1$. Indeed a sector of width $h\ge1/M$ contains $O(R^2 h)$ points by enlarging by fixed balls. Sum over dyadic widths starting at $S/M$. This estimate also applies to the unsigned squares. The two retained sectors are disjoint for large $M$ even for opposite directions. Cauchy–Schwarz and then $S\to\infty$ prove the cross estimate.

Inside each retained sector the sum of positive squares is at most $D$ times its area integral plus $o_S(RM)$. To see this tile by squares of side $\sqrt M$. The functions $R[g_j]_+^2/M^2$ are uniformly bounded and vary by $o_S(1)$ on such a square meeting the sector. Indeed $|\nabla\Theta_j|=O_S(1/M)$ there and $|G_M'|\le C M^2$, while $|\nabla\theta_y|\le 1/R$ in the annulus. The squares meeting the boundary cost area $O_S(R\sqrt M)=o(R^2/M)$. Apply the square packing bound and sum.

Let $I$ be the limiting interval, $\rho=r/R$, $s=M\delta_j$ and $G(s)=\int_I e^{-ius}du$. In the area integral divided by $RM$, $G_M(s/M)/M$ converges uniformly on $[-S,S]$ to $G(s)$. The phase is $R\rho(1-\cos(s/M))$. For each $s\ne0$ its slope in $\rho$ tends to infinity by (2). Averaging the positive square over $1\le\rho\le2$ gives $|\kappa G(s)|^2/4$ in the limit, since the mean of $[\cos t]_+^2$ is $1/4$. Dominated convergence, followed by $S\to\infty$, gives the limiting integral
$$
                   \frac{|\kappa|^2}{4}\int_{\mathbb R}|G(s)|^2 ds
                     =\frac{2/\pi}{4}\,2\pi l=l.
$$
Here the factor $1/r$ in the square cancels $r$ in the area element. This proves (9). Squaring (8) after the positive-part bound and using Cauchy–Schwarz gives (7).

The interval $[-(1-\delta)M,(1-\delta)M]$ works for each fixed $\delta>0$ under (3). Indeed the fixed-disk Bessel coefficient bound costs at most $\exp(|m|\log(2+|m|)+O(|m|+1))$ by the series on a small circle. This proves the cost 4 lower bound. If the patterns agree exactly, the outgoing central corrections agree separately for both inputs by Rellich uniqueness and the common disk traces. By (5) the growing-disk hypothesis of the [extension past twice the prepared order](past-twice-the-prepared-order.md) holds. That result supplies the interval $[-(2+\epsilon)M,(2+\epsilon)M]$ for a fixed $\epsilon>0$. This proves the strict bound $8+4\epsilon$.

## 3. If the second pattern is very small

Assume $F_1=0$ and the smallness in part 3. Write $f_{j,m}=(p_j-p_j^0)_m$ and $v_j=(S_K-S_W)p_j$ for the outgoing difference at fixed input. Thus $v_1=0$. By (8) of the [sharp-error proof](sharp-error-after-calibrating-two-waves.md),
$$
               \|((v_{20})_m)_m\|_{\ell^2}
                        \le \exp(-(2u-o(1))M\log M),             \tag{10}
$$
where the outgoing basis is $H_{|m|}(r)e^{im\theta}$. Indeed (2) gives its small interaction assumption, the norm in (1) is bounded on the subsequence, and the tail there is $\exp(-4M\log M+O(M))$. In those estimates one may replace a fixed multiple of $\sqrt R$ for $M$ by (2). The recurrence bounds and the tail estimate use $M^2/R$ bounded and absorb fixed powers of $R$ in $\exp(O(M))$, which holds here.

We explain the two signs that (10) controls. Use the shape parametrization and equation (10) in Section 2 of that proof. The first exact pattern and (3) give comparison circles $\alpha,\beta$ tending to $a,b$ and real radial perturbations $h_\alpha,h_\beta$ with $C^2$ norm at most $\tau=\exp(-(1-o(1))M\log M)$, by varying the one free radial parameter at the same value. The proof there uses the input error bound only through the linear perturbation size $O(\tau)$ and the quadratic remainder $O(\tau^2)$ on the fixed outgoing circle. Fix a small $\delta>0$ and use positive integers $q$ with
$$
                  (1-\delta)M\le q\le(u-\delta)M.
$$
For the four labels $j=1,-1,20,-20$ take relative order $q$ and put $n=q+j$. Negative labels mean conjugating the corresponding field, so write $f^*_{j,n}=f_{j,n}$ for $j>0$ and $f^*_{j,n}=\overline{f_{-j,-n}}$ otherwise. With $\lambda=\alpha/\beta$ the four equations take the form
$$
  M_j(q)
     \binom{(h_\beta)_q}{\lambda^q(h_\alpha)_q}
       =-\big(1+o(1)\big)\frac{(\beta/2)^n}{n!}\, f^*_{j,n}
          +o(M^{-A})\frac{(\beta/2)^n}{n!}                       \tag{11}
$$
for every fixed $A$. Here the rows converge to $(Z'_{|j|}(b),-(a/b)^j Z'_{|j|}(a))$. Indeed the fixed-radius Hankel ratio is $\lambda^n(1+O(1/n))$. The quadratic error before dividing by $(\beta/2)^n/n!$ is at most $\tau^2\exp(O(M))$. The outgoing term from (10) costs at most $\exp(-(2u-o(1))M\log M+n\log M+O(M))$ before division. Both errors have the stated gain because $u\le2$ and $q\le (u-\delta)M$.

The positive rows $1,20$ have an invertible limiting matrix by the [crossing calculation](plane-wave-terms-at-the-crossing.md), equations (1) and (5). Their input coefficients are $O(\sqrt M)$ by the same estimates as (4), including the exact kernel matrix bound. Solve with these rows and substitute into the two negative ones. The ratio of the largest positive-row factor to the factor at $j=-1$ is $O(M^{-2})$ by the factorials, and at $j=-20$ the gain is larger. Thus both negative-order errors tend uniformly to zero throughout this range of relative orders.

For $\delta>0$ sufficiently small, the preceding range and the fixed-disk bound through $(1-\delta/2)M$ give (7) on the interval
$$
                      [-(u-2\delta)M,(1-\delta)M] .
$$
The extra margin absorbs the fixed shifts by $1,20$. Letting $\delta\downarrow0$ proves part 3's lower bound.

## 4. Positive controls on a triangular lattice

We attain the lower bound 4 using the unit triangular lattice $\Lambda$ of density $D$. Use a nonnegative smooth function $W_0$ supported in $(1,2)$ with integral one and $\int W_0^2$ as close to one as desired. Let $P$ be a nonnegative real even trigonometric polynomial with Fourier coefficient at $-1$ equal to 1 and normalized mean square as close to 4 as desired. Such polynomials are obtained by Fejér approximation of $4[\cos t]_+$ followed by division by the first coefficient. This function has first coefficient 1 and mean square 4. Keep both choices fixed until the end. Define
$$
       T(z,\theta)=|z|P(\theta-\arg z),\qquad T(0,\theta)=0.
$$
Each Fourier coefficient in $\theta$ is Lipschitz in $z$, with a constant depending only on $P$. This follows by separating the change in modulus and the angular change at the smaller modulus. The coefficient at $-1$ is $z$.

Use controls $z_j=(z_{jm})_{|m|\le M}$ of norm at most $\sqrt M$ and trigonometric polynomials $b_j(\theta)$ of degree at most $M$ defined by
$$
      -i\kappa(-i)^{|m|} b_{jm}=(p_j^0-P_{e_j})_m+z_{jm}.
$$
They satisfy $\|b_j\|_2\le C\sqrt M$, $\|b_j\|_\infty\le CM$ and $\|b_j'\|_2\le CM^{3/2}$ with normalized angular measure. On $\Lambda$ use
$$
 \eta_y=\frac{W_0(r/R)}{2\pi D R\sqrt r}\,
          \left(1+\sum_{j=1,20} T(b_j(\theta_y),\Theta_j(y))\right). \tag{12}
$$
Omit the fixed sites with $W_0=0$. The other strengths are strictly positive, so the radii $\exp(-\pi/(2\eta_y))$ vary continuously with the controls. They are exponentially small in $R$ under (2). In particular all components are disjoint. These weights satisfy $\|\eta\|_\infty\le C M/R^{3/2}=o(1/R)$ and $\|\eta\|_2\le C\sqrt{M/R}$. For the second estimate use, for $f$ on the angular circle,
$$
  R^{-2}\sum_{y\in\Lambda,\ R\le r\le 2R}|f(\theta_y)|^2
           \le C\big(\|f\|_2^2+R^{-2}\|f'\|_2^2\big).             \tag{13}
$$
Indeed partition the circle into intervals of length comparable with $1/R$. Each has $O(R)$ centers in its sector by separation. Apply the one-dimensional supremum estimate on each interval.

Here is the oscillatory sum estimate needed for this lattice. For fixed smooth $W_*$ supported in $(1,2)$, fixed real $q$ and real vector $v$, put
$$
       S_R(f;q,v)=\frac1{2\pi D R}
            \sum_{y\in\Lambda}\frac{W_*(r/R)}r
                        f(\theta_y)e^{i(qr+v\cdot y)} .
$$
Use zero weight at the origin. Suppose $\|f\|_2\le C\sqrt M$ and $\|f'\|_2\le CM^{3/2}$. Uniformly for such $f$ we have
$$
 S_R(f;q,v)=
 \begin{cases}
 (\int W_*)\int f(\theta)\,d\theta/(2\pi)+o(1), &q=0,\ v=0,\\
 o(1),&q\ne0\ \text{or }(q=0,\ 0<|v|\le2).
 \end{cases}                                                       \tag{14}
$$
To prove this, discard Fourier orders above $R^{3/4}$ in absolute value. By (13) and Cauchy–Schwarz their contribution is $O(M^{3/2}R^{-3/4}+M^{3/2}/R)=o(1)$. The sum of absolute Fourier coefficients retained is $O(M)$ by Cauchy–Schwarz with weights $1+(m/M)^2$. For a single remaining mode $e^{im\theta}$, periodize the smooth compactly supported summand over the lattice and use its Fourier series at zero. With reciprocal vectors $G$ satisfying $G\cdot y\in2\pi\mathbb Z$ for $y\in\Lambda$, the terms are
$$
   \frac1{2\pi}\int_1^2\int_0^{2\pi} W_*(\rho)
       e^{iR\rho(q+(v-G)\cdot(\cos\theta,\sin\theta))+im\theta}
                                                   d\theta\,d\rho .
$$
For $|G|$ above a fixed large bound, integrate four times along $G/|G|$ in the scaled Cartesian variables, using a fixed angular partition if needed. The phase divided by $R$ includes $(m/R)\theta$ with bounded derivatives on each patch. Its directional derivative has size at least $|G|/2$, with all higher derivatives uniformly bounded. This gives the summable bound $C(R|G|)^{-4}$. For the remaining finite set with $v\ne G$, the angular integral is $O(R^{-1/2})$ uniformly in $\rho,m$. Indeed $|m|/R=o(1)$, so near the two stationary angles the second derivative has magnitude at least $cR$, and off these neighborhoods the first derivative has magnitude at least $cR$. One may remove intervals where the first derivative is below $\sqrt R$ and integrate by parts on the remaining monotone pieces. For $v=G$ and $q\ne0$ use radial integration by parts. When $q=0$ the only retained resonance is $v=G=0$ because the shortest nonzero reciprocal length is $4\pi/\sqrt3>2$. Summing the errors costs $O(M/\sqrt R)=o(1)$, proving (14).

Substitution of (12) into (4) gives (14) with $W_*=W_0$. For the term from the $n$th Fourier coefficient of $T(b_i,\cdot)$ and output $j$, the phase has
$$
                       q=1+n,\qquad v=e_j+n e_i .
$$
The amplitude includes $e^{-im\theta}$ with $|m|\le M$ and satisfies the two norm estimates by Lipschitz dependence on $b_i$. Only $n=-1$, $i=j$ contributes a main term, namely $b_{jm}$. For opposite waves the possible $v=0$, $q=2$ is harmless in (14). The baseline 1 also has no main term. Consequently, with $\Pi_M$ extracting the coefficient vector,
$$
   \Pi_M\big(P_{e_j}+S_A(P_{e_j}+w_j)-p_j^0\big)=z_j+o(\sqrt M)
                                                                    \tag{15}
$$
uniformly for all controls and bounded $w_j$ in $Y$.

### Cost of these controls

For $\|z_j\|_2=o(\sqrt M)$ we claim
$$
                   \mathcal E_R\longrightarrow
                        \left(\int W_0^2\right)\int P^2\frac{d\theta}{2\pi}.
                                                                    \tag{16}
$$
Write $\Psi(y)$ for the parenthesis of (12). The cost equals $1/(2\pi)$ times the sum in (14) with $W_*=W_0^2$ and summand factor $\Psi(y)^2/M$ in place of the amplitude and phase. The baseline 1 and its cross terms give $o(1)$ by (13). The cross term between different directions also gives $o(1)$. In fact each $b_j$ is a constant multiple of the Dirichlet kernel centered at $\alpha_j+\pi$, plus a term of norm $o(\sqrt M)$ with derivative norm $o(M^{3/2})$ from the controls and fixed target. Apply (13) to the errors. Off any fixed neighborhood of its center the Dirichlet kernel is bounded. Split the sum into disjoint fixed neighborhoods and their complement, using Cauchy–Schwarz and (13) there.

For the square of each individual $T$ expand $P^2$ into its finite Fourier series. Each angular amplitude, including the division by $M$, satisfies the hypotheses of (14). Indeed $|b|^2 e^{-in\arg b}$ has first derivative bounded almost everywhere by $C_n |b||b'|$. Only its zeroth modulation survives. Thus the cost is
$$
  \frac1{2\pi}\left(\int W_0^2\right)\left(\int P^2\frac{d\theta}{2\pi}\right)
                     \frac{\|b_1\|_2^2+\|b_{20}\|_2^2}{M}+o(1).
$$
The last quotient tends to $4/|\kappa|^2=2\pi$ by the coefficient definition. This proves (16).

## 5. Solving with the actual returns and the first full pattern

Use the first-wave local parametrization at the reference scalar $g_0$ as in [Section 4 of the sharp-error proof](sharp-error-after-calibrating-two-waves.md). For $p$ close to $p_1^0$ in $X=C(\overline B_L)$ restricted to regular Helmholtz solutions, this gives strictly nested analytic walls $K(p),W(p)$ and a common central outgoing correction $w(p)$ for that input. The graphs and correction are locally Lipschitz, as are the central solution operators to the outgoing norm. Denote the regular field reconstructed from the orders $|m|\le M$ by $\mathcal P_M$.

For each control pair solve, in this order,
$$
 \begin{aligned}
 p_1 &=p_1^0+(1-\mathcal P_M)
             \big(P_{e_1}+S_A(P_{e_1}+w(p_1))\big),\\
 p_{20}&=p_{20}^0+(1-\mathcal P_M)
       \big(P_{e_{20}}+S_A(P_{e_{20}}+S_{K(p_1)}p_{20})\big).
 \end{aligned}                                                     \tag{17}
$$
For a regular solution bounded by $B_0$ on $B_{R/2}$, the norm of its tail on $\overline B_L$ is $\le B_0(C/M)^M$. Indeed for $M<|m|\le 2M$ use (6) to extract coefficients bounded by $C\sqrt R B_0$ and the fixed-disk Bessel series. Above $2M$ use the circle of radius $\sqrt{2M}$, where the alternating series gives $J_n(\sqrt{2M})\ge(3/4)(\sqrt{2M}/2)^n/n!$ for $n>2M$. The remaining sum is at most $C B_0(L/\sqrt{2M})^{2M+1}$. Powers of $R$ are absorbed in $C^M$ by (2). These estimates and (5) make (17) contractions on fixed small balls for large $M$. Their solutions are continuous in the controls by the uniform contractions and the continuous finite disk response. They satisfy (3) with upper bound $(C/M)^M$.

Use the two resulting central outgoing waves as $w_j$ in (15). On the product of the two closed coefficient balls, map the controls to the negative errors in (15), that is, subtract its left sides from $z_j$. This is a continuous map into the balls for large $R$. Brouwer's theorem gives a fixed point, necessarily with $\|z_j\|_2=o(\sqrt M)$. Now the low coefficients agree exactly with the targets. Equation (17) gives the actual inputs without any projections. Adding the corresponding central and array corrections satisfies both sets of boundary conditions for $A\cup K$. At the first incidence the same correction works for $A\cup W$ by the defining property of $w(p_1)$. Both exteriors are connected. In particular $F_1=0$ and (16) holds.

We recall why the second pattern obeys the upper bound with exponent 2. At the fixed scalar $g_0$ the map from the inputs to the central difference $v_{20}$ is analytic and its constant term is zero. Its linear term has only orders $|m|\ge M-20$. The second input perturbation has only $|m|>M$, and a mode $m$ in the first can move the circles at linear order only in modes $\pm(m-1)$ by rotation covariance. Multiplication by the base angular mode 20 gives the assertion. This is the rotation calculation at the end of [the sharp-error proof](sharp-error-after-calibrating-two-waves.md). The linear trace on $r_0$ is bounded by $(C/M)^M$. Dividing each coefficient by the fixed-radius Hankel value for those high orders gains another factor $(C'/M)^M$ in the outgoing coefficient norm, by the factorial asymptotic. The nonlinear remainder has this combined bound directly by the quadratic estimate in the trace norm. Equation (8) of that proof, as used for (10), gives $\|F_{20}\|_\infty\le\exp(-2M\log M+O(M))$.

Finally take successively better fixed $W_0,P$ with the product in (16) tending to 4. For the $n$th choice take a threshold above which the cost is within $1/n$ of that product, $R\|\eta\|_\infty<1/n$, the graph distances are below $1/n$ and the exponents in the input and second-pattern upper bounds lose at most $1/n$ on the $M\log M$ scale. Choose increasing thresholds and use the $n$th construction up to the next threshold. This gives cost tending to 4, (2)–(3), $F_1=0$ and the upper bound with limiting exponent 2. Part 3 excludes any subsequence with limiting exponent strictly larger, giving the claimed equality on the logarithmic scale.

**What worked and what remains.** Taking the positive part in (8) uses the physical sign of the disk response and accounts for a factor four in the cost. The matching construction uses that same positive part after smoothing. A family trying to convert the optimal preparation into exact equality must more than double the cost, change the assumptions on the array or leave this regime of inputs and walls. The argument does not decide what happens at larger cost.

**Finite checks.** The [script](check_preparation_cost.py) verifies the positive-part integrals, the cost factors and the factorial powers of the two negative orders. It also tests the leading lattice response alone, using the unsmoothed positive part, the full radial interval and only the plane-wave cancellation terms. In that test the comparison cost before passing to the limit is $4+2/M$. Each cancellation is the real projection onto the desired incident cancellation, averaged over the $2M+1$ orders, with target 1.

| $R$ | $M$ | Cost divided by $4+2/M$, opposite | Mean cancellation, opposite | Cost divided by $4+2/M$, perpendicular | Mean cancellation, perpendicular, first wave |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 2 | 0.991 | 0.867 | 1.034 | 0.868 |
| 256 | 3 | 1.002 | 0.904 | 1.042 | 0.904 |
| 1024 | 4 | 1.019 | 0.937 | 1.051 | 0.937 |

The finite costs are already close to the normalization. The raw cancellation is incomplete and the cost ratios need not converge monotonically. This experiment omits disk interactions, input correction and wall motion. Equations (4) and (15)–(17) are needed for the existence statement.
