# The first missing angular order survives errors on a growing disk

Can one repair the calibrated two-plane-wave examples by changing the illumination arriving at the center by much more than the small difference of the two patterns? We give an exclusion on a disk of radius proportional to the number of angular orders prepared. On that disk the permitted changes are exponentially small. The radius of this disk can have any fixed positive proportionality constant.

## 1. Result for the two actual central inputs

Use the [planar circular pair](two-prescribed-annulus.md) with $k=1$, radii $a<b$, angular orders $1,20$, reference regular inputs $p_j^0$ and total fields $Z_j(s)e^{ij\theta}$, $j=1,20$. Let $q_{j,d}=Z_j'(d)$ for $d=a,b$. The two radial zero curves have different slopes. Fix a sufficiently large $L>b^2/a$ and any $\rho>0$. Denote by $X$ the uniform norm on $\overline B_L$. Coefficients of a regular field use the basis $J_{|n|}(s)e^{in\theta}$.

**Theorem.** Let $M\to\infty$ through integers. Suppose the regular inputs at the two central obstacles are
$$
                 p_j=p_j^0+E_j+f_j,\qquad j=1,20.
$$
Require the preparation errors $E_j$ to satisfy, for fixed $A>0$,
$$
 \|E_j\|_X\le(A/M)^M,\qquad
                \|E_j\|_{C(\overline B_{\rho M})}\le e^{A M}.     \tag{1}
$$
Put $N=M+1$, $l=N+20$. Assume
$$
       |E_{20,-N}|\ge c>0,\qquad
             |E_{1,1+l}|+|E_{1,1-l}|=o(M^{19}).                 \tag{2}
$$
There exists a constant $D>0$ depending on the fixed setup such that if
$$
                    \|f_j\|_{C(\overline B_{\rho M})}\le e^{-DM}, \tag{3}
$$
no two $C^2$ radial graphs tending in $C^2$ to the circles can give identical outgoing corrections for both inputs along the sequence. Both $E_j$ and $f_j$ are Helmholtz solutions on the indicated disks. It suffices that the hypotheses hold for the inputs of the smaller obstacle and that its total fields vanish on the larger wall.

Unlike the original [three-order test](sharp-error-after-calibrating-two-waves.md), the norm of the **actual** errors on the fixed disk is allowed to be as large as $(A/M)^M+e^{-DM}$. In particular, estimating their quadratic contributions at all orders by the square of this norm would lose the effect we need. No low-order vanishing is assumed of $f_j$.

### Consequence for the physical arrays

Take the two individual plane waves, distant disks $A_R$ and central walls $K,W$ of the [calibrated construction](adding-weak-obstacles-to-two-calibrated-waves.md), with $M\asymp\sqrt R$. More generally the distant disks need only satisfy (3) of that proof, (1)–(2) above for their preparation errors
$$
       E_j=V_j+T w_j^0-p_j^0,\qquad
       V_j=e^{ie_j\cdot x}+S_{A_R}(e^{ie_j\cdot x}),\qquad
       T w=S_{A_R} w .
$$
Here $e_1,e_{20}$ are any two prescribed distinct directions and $w_j^0$ are the reference outgoing corrections. The original arrays satisfy (1) with a polynomial bound on the growing disk, by [the distant disk estimates](sharp-error-after-calibrating-two-waves.md).

For any fixed $d>0$ place additional common obstacles $C_R$ in
$$
                     dM\le |x|\le R/4 .
$$
Assume the combined obstacles are admissible with separated components and
$$
 t=\min_{h=1\ {\rm a.e.\ on}\ C_R}\|h\|_{H^1(\mathbb R^2)}^2
                         \le e^{-D' M}.                          \tag{4}
$$
For sufficiently large fixed $D'$ these two prescribed plane waves distinguish $A_R\cup C_R\cup K$ from $A_R\cup C_R\cup W$ for all sufficiently late configurations. There is no bound on the number of added components or on the ratio of their largest to smallest radii from the origin. We prove this in Section 4, using $\rho$ smaller than $d/2$. An empty collection is permitted.

## 2. Bounds on the regular modes

Use $\lambda=a/b$. Include rows $m=-1,-20$ by conjugating the corresponding positive row, and remove $e^{im\theta}$ in every row. For relative order $k$ the radial order is $n=|k+m|$. In this proof $k$ is an angular index. The wavenumber has been set to one.

For $1\le u\le\lambda\alpha M$, with $\alpha>0$ small and fixed, use
$$
       W_a(k)=u^{\min(|k|,2M)},\qquad
       W_b(k)=\lambda^{-|k|}W_a(k),\qquad
       \|v\|_d=\sum_k(1+|k|)W_d(k)|v_k| .                          \tag{5}
$$
The norms are submultiplicative. Write $P$ for the sum in these norms of the regular perturbation traces on the reference circles, with each row at its own weights. Include the regular coefficients themselves for finitely many small orders to avoid dividing by zeros of $J_n$.

We claim there is a fixed $C_0$ independent of sufficiently small $\alpha$ such that
$$
                           P\le (C_0\alpha)^M                     \tag{6}
$$
for all sufficiently large $M$, taking $D$ large after $\alpha$ is fixed. In addition the part from $f_j$ can be bounded by $\alpha^{3M}$.

Here are useful elementary radial estimates. At $0<s\le n/2$ one has
$$
  J_n(s)\ge\frac{(s/2)^n}{n!}\exp(-s^2/(2n))
                    \qquad(n\ge1).
$$
Indeed $w=s J_n'/J_n$ satisfies $s w'=n^2-s^2-w^2$. The function $n-s^2/n$ starts below $w$ for small positive $s$ by the series and cannot first cross it from below there, by substitution in the equation. The positive lower bound on $w$ prevents a first zero of $J_n$. Integrate the inequality for the log of $J_n(s)/s^n$. For fixed $d=a,b$, $|J_n(d)|\le C(d/2)^n/n!$ by the series. Thus comparing the angular trace of a regular field of norm $B$ on $\overline B_{\rho M}$ to the one at $s=c_1\min(n,M)$, with $0<c_1<\min(1/2,\rho)$, bounds its order $n$ trace on a fixed circle by
$$
                      C B\left(\frac{C_2}{\min(n,M)}\right)^n .  \tag{7}
$$
The finitely many low orders are controlled by a fixed smaller circle.

The weights at either wall are bounded by $(\alpha M)^{n+20}$. For $n\le M$ use the fixed-disk bound of (1) directly on the trace. Summing costs at most a fixed polynomial in $M$ times $(A\alpha)^M$. For $n>M$ use (7) and sum the geometric tail with ratio $C_2\alpha<1/2$, including the polynomial factor and $e^{AM}$. This proves (6) for $E_j$ after increasing $C_0$. For $f_j$ use (7) also at $n\le M$, where $(C_2\alpha M/n)^n\le\exp(C_2\alpha M/e)$. Now choose $D$ large enough for the stronger asserted bound.

## 3. The two wall equations

Suppose the two corrections agree. At fixed radii outside $b$ both outgoing perturbations have Cauchy data $O(\gamma)$ and the log displacements $h_a,h_b$ of the walls are $O(\gamma)$ in $C^2$, where
$$
                      \gamma=(A/M)^M+e^{-DM}.
$$
This follows from [the moving-wall parametrization](continuation-through-the-inner-wall.md). In detail, the first input gives both graphs in terms of that input and one scalar. The second outgoing coefficient of order 20 has a nonzero derivative in this scalar by the different radial slopes. One real equation therefore fixes the scalar near its circular value, analytically in the two inputs, as in [Section 2 of the quadratic calculation](quadratic-obstruction-to-distant-arrays.md). The continuation argument applies to both rows separately since both corrections agree.

Let $x_{d,m,k}$ be the regular perturbation trace and $y_{d,m,k}$ the outgoing perturbation trace on the reference circle $d$, with the row phases removed as above. For negative $m$ the Hankel function $H_n^m$ is of second kind, for positive $m$ it is of first kind. Write $X_1$ for the sum of the norms (5) of the graphs and the $y$ traces, and $E$ for that of the nonlinear terms $\mathcal R$ in
$$
 \begin{aligned}
 x_{d,m,k}+y_{d,m,k}+d q_{|m|,d}(h_d)_k+\mathcal R_{d,m,k}&=0,\\
           y_{b,m,k}&=D_{m,k}y_{a,m,k},\qquad
              D_{m,k}=H_n^m(b)/H_n^m(a).
 \end{aligned}                                                    \tag{8}
$$
Section 3 of [the component count proof](component-count-on-a-complete-ring.md) gives
$$
                      X_1\le C(P+E+M^{C}\gamma).                   \tag{9}
$$
Indeed the first two rows after elimination of the outgoing terms have a uniformly bounded inverse on large relative orders, because $W_b/W_a=\lambda^{-|k|}$ and $\lambda^{-|k|}D_{m,k}\to\lambda^m$ for positive $k$ tending to infinity. Negative orders follow by conjugation. On the fixed remaining orders the weight is at most a fixed power of $M$.

We spell out the change needed in the nonlinear estimate, because the largest weight parameter in (5) now grows. For some $\eta>1$ the same graph and outgoing norms with uncapped weights $\eta^{|k|},(\eta/\lambda)^{|k|}$ are $O(\gamma)$. This is the argument of [Sections 2 and 4 of the count proof](component-count-on-a-complete-ring.md). The inner continuation and the simple radial zero first give $o(1)$ on a fixed stronger strip. On a smaller strip the radial displacement estimate absorbs the nonlinear terms as $o(1)$ times the graph norm. The input contributes $O(\gamma)$ there by the fixed-disk Bessel ratios, taking $\eta$ close to one and $L>b^2/a$. This proves the stated rate by the same two-row estimate with only fixed weights at low orders.

Set $J_*=\lceil C_3 M\log M\rceil$ with $C_3$ sufficiently large. As long as $J_* X_1\le1$ we have
$$
                  E\le C J_* X_1(P+X_1)+C\gamma X_1.              \tag{10}
$$
For $|k|\le J_*$ this follows from the log-radius Bessel equation. Evaluating the radial factor at $d e^{h_d}$ instead of $d$ costs in the norm algebra at most $C(1+|k|)X_1\exp(C(1+|k|)X_1)$ times the size of the radial term, by [estimate (11) there](component-count-on-a-complete-ring.md). For larger orders the ratio of the weights in (5) to the fixed uncapped weights is at most
$$
                  (\lambda\alpha M)^{2M}\eta^{-|k|}.
$$
Choose $C_3$ so that this is at most $\eta^{-|k|/2}$ for $|k|>J_*$. This extra exponential absorbs the factor $1+|k|$ and the radial exponential, using the fixed-strip bound just proved. The reference radial remainder costs $O(X_1^2)$. These bounds prove (10) and justify the convergent evaluations in (8).

At $u=1$ we have $X_1=O(\gamma)$. All the norms depend continuously on $u$ by the uncapped strip bound. Combining (6), (9) and (10) shows, for $C_0\alpha<1/2$ and $D$ sufficiently large,
$$
            X_1\le C(C_0\alpha)^M,\qquad
            E\le C J_*(C_0\alpha)^{2M}.                          \tag{11}
$$
Indeed at a first value with $X_1$ equal to a sufficiently large constant times $(C_0\alpha)^M$, (10) is of smaller order and (9) contradicts equality.

At $u=\lambda\alpha M$, take order $l$ in (8) and subtract $D_{m,l}$ times the inner equation from the outer one. Multiply by $W_b(l)=(\alpha M)^l$. The scale of the regular term in row $-20$ is
$$
                L_M=(\alpha M)^l J_N(b)
                      =\exp\big(M\log(e b\alpha/2)+o(M)\big)
$$
by Stirling and the fixed-radius series. Fix $\alpha$ so small that $(C_0\alpha)^2<e b\alpha/2$ and $\alpha^3<e b\alpha/2$. Then the remainders in (11) and the entire contribution of $f_j$ are $o(L_M)$. The multiplier of the regular coefficient of absolute order $n$ after subtraction is $J_n(b)(1+O(\lambda^{2n}))$. In rows $1,-1$ the orders are $N+21,N+19$. By (2) their regular terms are $o(L_M)$ since the corresponding Bessel ratios are $O(M^{-21})$ and $O(M^{-19})$. The same two-row inverse therefore bounds both weighted graph coefficients by $o(L_M)$. This contradicts row $-20$, whose regular term by (2) has modulus at least $(c/2)L_M$. This proves the theorem.

## 4. Sending the added collection outwards

For clarity we give the estimates needed when the support of the added material grows. The same estimates will also be useful before the scale $dM$ is reached. Write $r=\min_{\overline C_R}|x|$, $r_+=\max_{\overline C_R}|x|$, and allow any $r\to\infty$ with $r_+\le R/4$. Use $t$ as in (4). Use
$$
                  B=\sqrt{1+\min(r_+,M)} .
$$
Suppose $Bt=o(1)$. We first record estimates **conditional on a two-wave match**, without (4).

For a separated group $C_R$ use $R^+$ for convolution by $(i/4)H_0^{(1)}$ and $R^0$ for convolution by $G=(2\pi)^{-1}K_0$. As in [the total variation estimate](component-count-on-a-complete-ring.md), write $\mu=(-\Delta+1)h$ for the positive equilibrium measure of total mass $t$. For an input $g$ given on a fixed-width neighborhood of $C_R$, put $B_g=\sup_x\|g\|_{H^2(B_2(x))}$ after a smooth cutoff to that neighborhood with uniformly bounded derivatives. We arrange a width larger than ten. Then the outgoing correction from $C_R$ can be written $R^+\sigma_g$ with
$$
 \begin{aligned}
       \|\sigma_g\|_{\rm TV}&\le Ct B_g,\qquad
       \|\sigma_g+g\mu\|_{\rm TV}\le C t^2 B_g,\\
       \int G(x-y)\,d|\sigma_g+g\mu|(y)&\le Ct B_g
                      \qquad(x\notin\overline C_R).
 \end{aligned}                                                     \tag{12}
$$
The constants are independent of diameter and count. We include the proof to avoid any dependence on a fixed compact support in these estimates.

Let $P$ denote minimum $H^1$ extension from $C_R$ and put $\mathcal Lg=(-\Delta+1)Pg$. For smooth compact tests $\psi$,
$$
 \langle\mathcal Lg,\psi\rangle
       =\int g\psi\,d\mu-\int(2\nabla g\cdot\nabla h+h\Delta g)P\psi.
                                                                    \tag{13}
$$
This follows by testing $gh$ against $P\psi$ as in [Section 1 of the count proof](component-count-on-a-complete-ring.md). The identity extends to $H^2$ data by approximation on the compact support for each configuration. When $|\psi|\le1$ on the material, $|P\psi|\le 2h$. When $|\psi|\le G(x-\cdot)$ there, $|P\psi|\le 2G(x-\cdot)$ by positive-part comparison with regularized point sources as in [equation (3) of the first-contact proof](first-contact-with-weak-obstacles.md).

Tile the plane by unit squares. The sums over squares of the local $L^8$ norms of $h$ and local $L^{4/3}$ norms of $\nabla h$ are $O(t)$. Indeed they are bounded for the kernel of $R^0$ and its gradient with the corresponding exponents, uniformly under translations, by the logarithmic singularity, the inverse-distance gradient and exponential decay at infinity. Integrate against $\mu$. On each square $\|\nabla g\|_8+\|\Delta g\|_2+\|g\|_\infty\le C B_g$ by the local Sobolev inequalities. Apply Hölder with exponents $8,4/3,8$ and $4,2,4$ in (13), summing over these squares. This gives the last two estimates of (12) for $\mathcal Lg-g\mu$ in place of $\sigma_g+g\mu$, and $\|\mathcal Lg\|_{\rm TV}\le Ct B_g$.

The kernel of $R^+-R^0$ has uniformly bounded $H^2$ norm on all translates of a radius-two disk. Near zero the common logarithm cancels and the second derivatives grow at most logarithmically. Away from zero the kernel and derivatives are bounded by the Bessel expansions. Thus its convolution with a finite measure has $B_g$ norm bounded by a constant times the total variation, also after the cutoff. Solve
$$
           \sigma_g=-\mathcal L\big(g+(R^+-R^0)\sigma_g\big)
$$
by contraction in total variation on measures supported on $\overline C_R$. In applying $\mathcal L$ take a cutoff equal to one near $\overline C_R$, for instance by smoothing the indicator of a fixed enlargement. At the solution $\sigma_g$ belongs to $H^{-1}$ by this identity, and $R^+\sigma_g$ has trace $-g$ by the projection equation. Exterior uniqueness identifies the field. Applying the estimates for (13) and $\int G(x-y)d\mu(y)=h(x)\le1$ proves (12).

For the original distant disks, [the disk estimates (4)–(5)](sharp-error-after-calibrating-two-waves.md) give, on $\overline B_{R/2}$,
$$
 \|V_j\|_\infty\le C\sqrt M,\qquad
 \|T w\|_\infty\le C\sqrt{M/R}\,\|w\|_Y,\qquad
 \|T R^+\sigma\|_\infty\le C\sqrt{M/R}\,\|\sigma\|_{\rm TV}.     \tag{14}
$$
Here $Y$ measures outgoing Cauchy data on a fixed circle outside $b$ and $\sigma$ is supported inside $\overline B_{R/4}$. For the last assertion the incident values near the distant disks are bounded by $C R^{-1/2}\|\sigma\|_{\rm TV}$ by separation. The sum of their squared local supremum norms is at most $CR\|\sigma\|_{\rm TV}^2$ by packing. The same disk estimate used for $w$ applies. Derivatives on $\overline B_{R/3}$ satisfy the same bounds by interior regularity.

We will also use
$$
       \|E_j\|_{C(\overline B_{\theta M})}\le e^{-H M}             \tag{15}
$$
for any fixed $H>0$, taking $\theta>0$ sufficiently small. Indeed the first $M$ orders are bounded on this disk by $(A/M)^M$ times at most $C M(C\theta M)^M$. For each order compare with its value on a fixed small circle and use $|J_n(x)|\le(x/2)^n/n!$ for real $x\ge0$ from the integral representation. For higher orders repeat (7) at $s=c_1 M$, estimating at $x\le\theta M$ instead of fixed $d$. This costs a sum of $e^{AM}(C\theta)^n$ for $n>M$. Thus $V_j$ is uniformly bounded on $B_{\theta M}$ by (14), (15) and the reference fields. This bound there, and the first estimate of (14) elsewhere, imply $B_{V_j}\le CB$ on the cutoff neighborhood of the added material. Indeed if $r_+$ exceeds $\theta M/2$ then $B$ is at least a constant times $\sqrt M$.

For the smaller central obstacle let $p_j,w_j$ be its actual input and correction, $\sigma_j$ the source at the added material. Suppress the incident index on the right when clear. Then
$$
 \begin{aligned}
 p_j&=V_j+T(w_j+R^+\sigma_j)+R^+\sigma_j\quad\text{on }\overline B_L,\\
 w_j&=S_K p_j,\qquad
 \sigma_j=\sigma_g,\qquad
 g=V_j+T(w_j+R^+\sigma_j)+w_j \quad\text{near } C_R .
 \end{aligned}                                                     \tag{16}
$$
These equations follow by checking the three boundary traces. The map in $w_j,\sigma_j$ is contractive in $\|w_j\|_Y+C_4\|\sigma_j\|_{\rm TV}$ for sufficiently large fixed $C_4$, then small $t$ and large $M$. Indeed the first equation followed by $S_K$ costs $o(1)$ on $w_j$ by (14) and $O(1)$ on the source by separation. The source equation costs $O(t)$ on both by (12), (14) and Green representation for $w_j$ on the support neighborhood. Thus
$$
     \|w_j\|_Y=O(1),\qquad \|\sigma_j\|_{\rm TV}=O(Bt),
     \qquad p_j\longrightarrow p_j^0\ \text{in }X.
$$
If both full patterns agree then by Rellich uniqueness the two obstacles give the same radiation separately from the common added components and the distant disks, using their equal total normal traces. Their central corrections therefore agree as well. The local analytic parametrization used in Section 3 gives
$$
 \|w_j-w_j^0\|_Y+\|h_a\|_{C^2}+\|h_b\|_{C^2}
                            \le C\sum_i\|p_i-p_i^0\|_X .
$$
Subtract $p_j^0$ in (16), writing the right side of the difference as $E_j+T(w_j-w_j^0+R^+\sigma_j)+R^+\sigma_j$. Absorb the $o(1)$ coefficient of the outgoing change from (14). This proves
$$
 \sum_j(\|p_j-p_j^0\|_X+\|w_j-w_j^0\|_Y)
      +\|h_a\|_{C^2}+\|h_b\|_{C^2}\le C\big((A/M)^M+Bt\big).      \tag{17}
$$

Finally if $r\ge dM$, the same subtraction on $\overline B_{\rho M}$ with $\rho<d/2$ gives
$$
          \|p_j-p_j^0-E_j\|_{C(\overline B_{\rho M})}
                              \le C\big((A/M)^M+Bt\big).
$$
Indeed the free kernel stays uniformly bounded there and (14) controls the return. Since $B\le C\sqrt M$, condition (4) with $D'>D+1$ implies (3) for large $M$. This contradicts the theorem. The empty case uses the same calculation with the source omitted.

**What worked.** The two wall equations can be tested with weights growing like $M$ per angular step up to a cutoff, because above it the fixed continuation strip still controls the radial evaluations. On this scale the nonlinear errors remain below the first missing order even for the larger perturbations in (3). The [checks](check_growing_disk.py) test the radial comparison and the choice of exponential weight.

**Limit.** The incident mode in (2) must still be present. This result alone does not control the case in which the nearest added material moves out much more slowly than $M$.
