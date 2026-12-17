# Unequal spacing and capacities at the critical circle

We give a version of the [periodic layer theorem](crossing-a-periodic-layer-at-the-critical-radius.md) with **no symmetry**. It also allows a row to move away from the critical circle by much more than one spacing, in a way that varies around the circle. The hypotheses concern the obstacles themselves.

Use the same sound-soft configurations $K_n\cup C_n,W_n\cup C_n$ in a fixed ball, $k=1$ in the plane, with central walls converging in $C^2$ to the [order 1 and 20 circles](two-prescribed-annulus.md) of radii $a,b$. Use closed solids, $C^2$ boundaries, connected exteriors and $W_n\cap C_n=\varnothing$. Put $p=b^2/a$. Assume the local capacity condition (1) of the periodic layer theorem, or its stated replacement by fixed clearance from the central pieces and two locally bounded rows relative to the gap.

In a fixed band $||x|-p|<d$ assume the common material consists of clusters $F_i$ with centers
$$
          y_i=R_i e^{\mathrm{i}\theta_i},\qquad i=0,\ldots,N-1,\qquad
          N=N_n\to\infty,\qquad h=1/N .
$$
Use cyclic indexing, with angles increasing by $2\pi$ after a turn. Assume
$$
       \sup_i|R_i-p|\to0,\qquad F_i\subset B_{\eta_n h}(y_i),
                       \qquad\eta_n\to0 .
$$
A cluster can be empty or contain any number of components. Define
$$
     g_i=\frac{\theta_{i+1}-\theta_i}{h},\qquad
     e_i=\frac{R_{i+1}-R_i}{h},\qquad
     m_i=\frac{1}{h}\operatorname{cap}_{B_{\rho h}(y_i)}(F_i).
                                                                    \tag{1}
$$
Here $\mathrm{i}=\sqrt{-1}$ in complex exponentials. The last capacity is the minimum of $\int|\nabla v|^2$ for zero data on the ball boundary and value one on the material, extended by one through it. Take zero for an empty cluster. Require $g_i\ge c>0$ and $g_i,|e_i|,m_i\le M$ uniformly. Fix $\rho>0$ small enough in terms of $p,c$ that even the balls of radius $4\rho h$ are disjoint for all large $n$.

**Theorem.** Suppose the total variation around the row of $q_i=(g_i,e_i,m_i)$ stays bounded, that is,
$$
                      \sum_i|q_{i+1}-q_i|\le M'.                  \tag{2}
$$
Then for every sufficiently large index at least one of the two prescribed full complex far fields distinguishes the obstacles. The directions can vary, be arbitrarily close, or be exactly opposite.

More generally it suffices to have
$$
 \lim_{\delta\downarrow0}\limsup_n
 \frac1N\sum_i\sum_{1\le |j|\le\delta N}
                  \frac{|q_{i+j}-q_i|}{|j|}=0.                   \tag{3}
$$
Indeed (2) bounds the average difference at shift $j$ by $M'|j|/N$. Also (3) holds under an average difference bound $M'(|j|/N)^\alpha$ for any $\alpha>0$. Neither (2) nor (3) requires all individual gaps to be regular.

For example take $\theta_i=\psi(ih)$ for a smooth increasing parametrization of the circle with derivative bounded below, $R_i=p+\epsilon_n f(ih)$ for a smooth periodic $f$ and arbitrary $\epsilon_n\to0$. Choose any bounded nonnegative periodic function $m$ of bounded variation, allowing jumps, and use disks of radii
$$
                \rho h\exp\{-2\pi/(h m(ih))\}
$$
where $m(ih)>0$, leaving the other sites empty. The annular capacitor gives $m_i=m(ih)$ exactly. The number of disks meeting a ball of radius $s$ is $O(1+s/h)$, and each has squared $H^1$ capacity $O(h)$ by a logarithmic cutoff. Thus these clusters satisfy the local capacity condition, and other common material outside the fixed band can be included subject to that condition. Even with nonconstant $m$ the total capacity can stay positive, for example if $m$ has a positive lower bound on an interval. For this assertion distribute equal masses totaling one uniformly over the disks of that interval. The logarithmic self energies sum to $O(N^{-1}(N+\log N))$, and the other terms are bounded by summing over angular separations at least $c|j|/N$ for $|j|\le N/2$. This bounds the squared $H^{-1}$ norm and gives the capacity lower bound by duality.

## 1. Replacing the clusters in a derivative calculation

Suppose agreement holds along a subsequence. Use the limiting fields and notation from Section 1 of the periodic layer proof. In particular $G_n$ consists of two real solutions bounded in local $L^2$ after normalization in the gap. In a smaller band around the critical circle these fields are bounded also in sup norm by the zero-extension estimate of [the cluster proof](passing-the-critical-circle-between-clusters.md). The limit on the inner side is $G^*$ and we write $V(\theta)=G^*(pe^{\mathrm{i}\theta})$. Take a fixed closed angular interval of positive length satisfying the access tests and the sign condition (3) of the periodic layer proof with strict margins. No axes for the actual array enter that sign calculation.

For one row $u_n$ of $G_n$ write $\nu_n=(\Delta+1)u_n$ in this smaller band after zero extension. It is a signed boundary measure. We need two estimates:
$$
   |\nu_n|(F_i)\le C h,\qquad
   \nu_n(F_i)=h m_i u_{i,n}+O(h^2(1+|\log h|)),                    \tag{4}
$$
where $u_{i,n}$ is the physical value at $x_i=y_i+\rho h e^{\mathrm{i}\theta_i}$. Moreover
$$
 \begin{aligned}
   |u_{i+j,n}-u_{i,n}|&\le C |j|h(1+|\log(|j|h)|)
                          &&(1\le |j|\le N/2),\\
   u_{i,n}&=u^*(pe^{\mathrm{i}\theta_i})+o(1) &&\text{uniformly in }i .
 \end{aligned}                                                     \tag{5}
$$

To prove these assertions let $v_i$ be the harmonic minimizer in (1), $0\le v_i\le1$. The derivative into the fluid of $1-v_i$ on the cluster is nonnegative, with total integral $hm_i$ by the energy identity. The solution of $-\Delta P=1$ in the perforated ball with zero boundary data is positive with total derivative into the fluid on the cluster at most $\pi\rho^2h^2$, by integration. Comparison of both signs of $u_n$ with $C(1-v_i+P)$ gives the variation estimate in (4). These arguments apply also to fluid regions bounded entirely by the cluster, with the same zero boundary condition.

As in Section 2 of the periodic layer proof, locally $u_n$ is the logarithmic potential of $\nu_n-u_n\,dx$ plus a harmonic remainder with bounded derivatives on a narrower band. On each circle $\partial B_{\rho h}(y_i)$ the gradient is at most $C(1+|\log h|)$ by the first estimate of (4) and separation. Indeed the own cluster is at distance at least $\rho h/2$ and the others at least a constant times their circular index distance times $h$. Hence the oscillation is $O(h(1+|\log h|))$. Compare both signs of $u_n-u_{i,n}(1-v_i)$ with this oscillation bound times $1-v_i$ plus $C P$. Taking derivatives gives the second estimate in (4).

For (5), when two evaluation points of this kind are distance $l$ apart, the near logarithmic integrals within $2l$ cost at most $C l(1+|\log l|)$ for small $l\ge c' h$. This follows by dyadic summation of (4) and the angular count $O(1+s/h)$ within radius $s$, using the fixed multiple of $h$ clearance at the evaluations. For farther sources use the kernel difference bound $Cl/\mathrm{distance}$ and the same count. The volume and harmonic terms are uniformly Lipschitz. This proves the first inequality since $|x_{i+j}-x_i|\le C|j|h$. Compare also with the point $(p-\epsilon)e^{\mathrm{i}\theta_i}$ for fixed small $\epsilon>0$. The same estimate holds for large $n$ since this point is clear of the clusters and the two points are within $2\epsilon$. Convergence on the inner circle of radius $p-\epsilon$ is uniform by interior estimates and continuation in the clear inner half-band. Let $\epsilon$ decrease to prove the second assertion.

Set $\phi_i=(\theta_i+\theta_{i+1})/2$. At the radial points $z=s e^{\mathrm{i}\phi_i}$, $s$ close to $p$, the contribution from the boundary measure to $2 e^{\mathrm{i}\phi_i}\partial_z u_n$ is, uniformly,
$$
       \frac{h}{2\pi}\sum_{j}
          \frac{m_{i+j}u_{i+j,n}}
               {s-R_{i+j} e^{\mathrm{i}(\theta_{i+j}-\phi_i)}}+o(1).        \tag{6}
$$
Here $j$ ranges over one set of representatives of least absolute value. In fact inverse distances cost at most $C/(h(1+|j|))$. Replacing the measure on each cluster by its mass at the center costs at most $C\eta_n/(1+|j|)^2$ by the derivative of this kernel, and the mass errors in (4) cost in total $O(h(1+|\log h|)^2)$. The other derivative contributions are uniformly equicontinuous by the argument for (6) in the periodic layer proof.

## 2. Finding enough rays

Condition (3) implies
$$
                         \frac1N\sum_i |e_i|\to0.                 \tag{7}
$$
Indeed compare $e_i$ with the average of $e_i,\dots,e_{i+k-1}$ for $k=\lfloor\delta N\rfloor$. The average error over $i$ is at most the expression in (3), since $1/k\le1/j$ for $1\le j<k$. The consecutive average telescopes and is at most $2\sup|R_i-p|/(kh)$ in absolute value. First send $n$ to infinity for fixed $\delta$, then $\delta$ down.

There are sets of indices $J_n$ of size at least $c_0 N$ with midpoint angles in the interior of our favorable interval, a fixed distance from its endpoints, such that
$$
 \sup_{i\in J_n}|e_i|\to0,\qquad
 \lim_{\delta\downarrow0}\limsup_n
     \sup_{i\in J_n}\sum_{1\le |j|\le\delta N}
                  \frac{|q_{i+j}-q_i|}{|j|}=0 .                   \tag{8}
$$
Indeed the upper spacing bound gives at least $2c_0 N$ indices in a fixed smaller interval, for suitable $c_0>0$. Use (7) to discard $o(N)$ indices with $|e_i|$ above a slowly decreasing threshold. Choose decreasing $\delta_l\to0$ so the mean in (3) at $\delta_l$ is eventually less than $c_0\,2^{-3l-2}$. For each $l\ge1$ discard indices with sum exceeding $2^{-l}$, imposing the first $L_n$ tests with $L_n\to\infty$ slowly enough for all these eventual bounds. The discarded fractions sum to less than $c_0/2$ for large $n$. This proves (8).

## 3. The sign of the derivative change

For $i\in J_n$ we prove the analogue of (4) of the periodic layer theorem:
$$
 2 e^{\mathrm{i}\phi_i}\partial_z G_n(s e^{\mathrm{i}\phi_i})
    =2 e^{\mathrm{i}\phi_i}\partial_z G^*(p e^{\mathrm{i}\phi_i})
                       + t_{i,n}(s)V(\phi_i)+o(1),\qquad
                 0\le t_{i,n}(s)\le C .                          \tag{9}
$$
The error tends uniformly to zero as $n\to\infty,\ s\to p$. Compare (6) at $s$ and at $p-\epsilon$ for fixed $\epsilon>0$, later sent to zero. Fix small $\delta>0$ and put $k=\lfloor\delta N\rfloor$. The terms outside $-k+1\le j\le k$ cost $C_\delta|s-p+\epsilon|$ in the difference by the angular separation. The equicontinuous remainder is also harmless.

For the near terms write
$$
       u=s-R_i-e_i h/2,\qquad
       D_j(u)=u-(e_i+\mathrm{i}R_i g_i)h(j-1/2),
$$
Replace $m_{i+j}u_{i+j,n}$ by $m_i u_{i,n}$ and the denominator by $D_j(u)$. The error at **either** observation radius is bounded by a constant times
$$
        \delta(1+|\log\delta|)
              +\sum_{1\le |l|\le k}\frac{|q_{i+l}-q_i|}{|l|}.     \tag{10}
$$
For the numerator use (5) and the inverse distance bound term by term, including the factor $h$ in (6). For the denominator use
$$
 \left|s-R_{i+j}e^{\mathrm{i}(\theta_{i+j}-\phi_i)}-D_j(u)\right|
 \le C h^2(1+|j|)^2+C h\sum_{1\le|l|\le|j|}|q_{i+l}-q_i|.
$$
This is the exponential Taylor remainder and telescoping both increments in (1), valid also for negative $j$. Both denominators have modulus at least $c' h(1+|j|)$ for these indices. After subtraction of reciprocals and multiplication by $h$, change summation order using $\sum_{j\ge l}(1+j)^{-2}\le 1/l$. This proves (10).

We may now set the slope $e_i$ to zero **in the coefficient of $j-1/2$**, keeping the same real $u$. The cost is $O(|e_i|)$ uniformly, without a logarithmic loss. Indeed pairing $j-1/2=\pm l$ gives
$$
       \frac{2u}{u^2-(e_i+\mathrm{i}R_i g_i)^2 h^2 l^2}.
$$
For small $|e_i|$ the derivative in the slope has modulus bounded by $C|u|h^2l^2/(u^2+h^2l^2)^2$. Summed with weight $h$ this is bounded independently of $u$, by splitting at $l=|u|/h$ and using $l\ge1/2$. At $u=0$ the pairs vanish identically.

Write $b_i=R_i g_i$. With zero slope the full symmetrically paired sum is
$$
    \sum_{j\in\mathbb Z}\frac{h}{u-\mathrm{i} b_i h(j-1/2)}
       =\frac{\pi}{b_i}\tanh\!\left(\frac{\pi u}{b_i h}\right).     \tag{11}
$$
For instance, integrating $\pi\tan(\pi z)/(z^2+x^2)$ around squares with real and imaginary coordinates $\pm L$ for large integers $L$ gives
$\sum_{l\in\mathbb Z+1/2}(l^2+x^2)^{-1}=\pi\tanh(\pi x)/x$ for real $x\ne0$. The tangent stays bounded on these contours and the poles away from the half-integers are at $\pm \mathrm{i}x$. Pairing gives (11), including zero by continuity. The omitted paired tail past $k$ costs $C|u|/(kh)$ by summing the inverse squares. This tends to zero for the first radius with $\delta$ fixed and costs $O(\epsilon/\delta)$ in the limit for the second. At $s=p-\epsilon$ the hyperbolic tangent tends uniformly to $-1$.

Thus (9) holds with
$$
       t_{i,n}(s)=\frac{m_i}{2 b_i}
             \left(1+\tanh\!\left(
                \frac{\pi(s-R_i-e_i h/2)}{b_i h}\right)\right).
$$
Indeed after pairing, (11) is bounded, so (5) permits replacing $u_{i,n}$ by the appropriate component of $V(\phi_i)$ with error $o(1)$. The reference derivative at $p-\epsilon$ is obtained by compact convergence. In the error bounds first take the upper limit for $n\to\infty,\ s\to p$, then let $\epsilon$ decrease at fixed $\delta$, then $\delta$ decrease using (8). The same nonnegative factor works for both real rows.

## 4. Completing the proof

Apply Section 3 of the periodic layer proof on the midpoint rays in $J_n$. It uses precisely (9) and the favorable interval, with no comparison between solutions at different angles in that step. To recall the mechanism, the two initial zero equations force $t_{i,n}=o(1)$ until the inner edge is reached, since $\det(V,B)\ne0$ there. At the edge switch to the common second coordinate of the outer and inner zeros. The real part of the derivative of the inner horizontal coordinate becomes
$$
           \lambda^2+t_{i,n}\Re(\alpha+\lambda\beta)+o(1),
$$
in the notation of (3) there. It stays positive with a uniform margin. The bounded derivative systems give uniform bounds for all four entries along these rays to a fixed short distance beyond $p$.

For the sector argument we need only two sufficiently close but distinct limiting angles. Pass to a Hausdorff limit of the selected angles. It has positive length since there are at least $c_0N$ of them, separated by at least $c/N$: their disjoint intervals of radius $c/(3N)$ are eventually contained in every fixed neighborhood of the limit. Choose the two angles closer than the fixed length allowed by the outer arc continuation in Section 3 of that proof. The intervening sector has the same four bounds by comparison, on a fixed disk about an intermediate point of the circle. The local gradient argument there supplies the contradiction.

**What worked.** At a positive fraction of the gaps the inverse-distance sum can be compared with a straight lattice. Pairing the two sides before estimating the radial slope avoids a logarithm that could overwhelm its smallness. The resulting change of derivative has the required sign without any reflection or rotation symmetry.

**Limit.** The result allows defects but the mean condition can fail, for instance for persistent alternating jumps in the scaled masses. The argument does not show that a general two-wave match would have to be near these central walls.

[Checks](check_uneven_crossing.py) test the straight lattice formula, the paired slope and tail estimates, the mean variation inequality and the replacement on a nonuniform row.
