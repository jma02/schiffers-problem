# Exact agreement for two prescribed plane waves in a common nonnegative potential

**Theorem.** In the plane fix $k>0$, two distinct incident directions, possibly opposite, and $\eta>0$. There are two concentric sound-soft disks of different radii and one continuous potential $Q$, supported in a compact set strictly outside both disks, with $0\le Q\le\eta$, for which the two disks give exactly the same full complex far fields for both plane waves in the equation
$$
                (\Delta+k^2-Q)U=0,\qquad U|_{\partial D}=0.           \tag{1}
$$
The scattered wave relative to each prescribed plane wave is outgoing. The four real fields in the gap between the disks are independent. The potential can start beyond any prescribed distance from the center. Its support radius is finite but can depend on that distance and the size bound.

Equation (1) has an extra coefficient. This is a construction in a common medium. The homogeneous sound-soft question requires $Q=0$ in all the fluid. We solve the two illumination equations with just one real, nonnegative coefficient and keep enough control to approximate it by obstacles. We also prove a variation result in Section 5.

Scale to $k=1$, rescaling the potential by $k^2$ on return. Use $\Phi(x)=iH_0^{(1)}(|x|)/4$ and $\mathcal G f=\Phi*f$. Thus $(\Delta+1)\mathcal G f=-f$ and the contribution from the potential is $-\mathcal G(QU)$. Uniqueness in (1) follows by the imaginary flux identity for real $Q$, Rellich uniqueness and unique continuation in the connected exterior, for example [Alessandrini's planar theorem](https://arxiv.org/abs/1004.4527). Existence in the construction also follows directly from the equations below.

## 1. The target and the exterior control

Use the [circular crossing](two-prescribed-annulus.md), with $a<b$ and the only angular orders at eigenvalue one on the annulus equal to $1,20$ in absolute value. For $j=1,20$ choose real $c_j,s_j$ of squared sum one so that
$$
 \begin{aligned}
 Z_j(r)&=c_j J_j(r)+s_j Y_j(r),\qquad Z_j(a)=Z_j(b)=0,\\
 V_j&=Z_j(r)e^{ij\theta}=p_j^0+w_j^0,\\
 p_j^0&=(c_j+i s_j)J_j(r)e^{ij\theta},\qquad
 w_j^0=-i s_j H_j^{(1)}(r)e^{ij\theta}.
 \end{aligned}                                                       \tag{2}
$$
Index the two prescribed plane waves by the same two labels. We will obtain exactly $V_j$ for $a<r<c$, where $c>b$ is sufficiently large. The four real quadratures are independent on any open subannulus by angular orthogonality.

Here is the elementary exterior control we use. Write $\phi_n=J_{|n|}(r)e^{in\theta}$. Fix a large disk $B_R$, and two targets $p_j^0+L_j(y)$ where each $L_j$ is a finite sum of $\phi_n$ with coefficients real linear in a real vector $y$ ranging in a fixed ball about zero. For arbitrarily small $\epsilon>0$ we may use a nonnegative smooth potential $Q^{\rm far}_y$ supported in finitely many fixed disjoint balls outside $B_{2R}$, affine in $y$, arbitrarily small in sup norm. With this potential alone let $B_j(y)$ be the total field of the prescribed plane wave restricted to $\overline B_R$. Let $T_y v$ be the correction in that disk for an outgoing input $v$ from the central region. Then
$$
       \|B_j-p_j^0-L_j\|_{C^1_y}+\|T\|_{C^1_y}<\epsilon .           \tag{3}
$$
Use sup norm on $\overline B_R$ for the regular field. The outgoing input is measured by $\sup_{|x|\ge 2R}\sqrt{|x|}|v(x)|$. All supports can be kept in the same balls as $y$ varies.

For clarity we give the modifications of the [disk array proof](two-prescribed-array.md) that yield (3). Approximate each prescribed wave on $\overline B_R$ by the plane wave integral $H_{\chi_j}$ of that proof within $\epsilon/8$, independently of $y$. Use the same group sizes, two radii $n,n+5\pi/2$, grids, phases and positive weights
$$
     \gamma=\alpha_r(y,\omega_l)/(2m\sqrt n)
$$
as there, with the densities of $p_j^0+L_j(y)$ as targets. The positive majorant can use a slightly larger parameter ball. Both $\gamma$ and its first derivatives are bounded by $C G(\omega_l)/(m\sqrt n)$, with an absolute bound on the derivatives relative to $G$ after enlarging the majorant. At each center $z$ replace the disk by a smooth nonnegative bump $4\gamma\,\chi_\rho(\cdot-z)$ of mass $4\gamma$, with $\chi_\rho$ of integral one supported in $B_\rho$, $0<\rho<1/4$.

For a regular input $f$ on the unit disk at $z$ its isolated correction at distance $s\ge2$ is
$$
 -i\gamma f(z)H_0^{(1)}(s)
       +O\left(s^{-1/2}\|f\|_\infty
                      (\rho\gamma+C_\rho\gamma^2)\right).
$$
Indeed on the bump the integral operator has norm at most $C_\rho\gamma$ by the integrable logarithmic singularity, and its inverse after adding the identity is given by the geometric series for large $n$. The first term follows by interior derivative bounds for $f$ and the outgoing kernel estimate. The same estimate for the derivative of the remainder holds with $\gamma$ replaced in the bound by $C G/(m\sqrt n)$, by differentiating the series. In particular the isolated operator and its first derivatives have the same absolute row bounds as in the disk proof up to fixed factors.

The normalized isolated sum over a group on any previously fixed compact set is therefore the target correction divided by $m$ up to $O(\rho/m)+o_n(1)$, also after differentiation. This uses exactly the oscillatory sums in the disk proof, whose amplitudes remain smooth and bounded for the finitely many derivatives. In the opposite case the constant cross phase cancels by $e^{2i(5\pi/2)}=-1$. Take $m$ large first and $\rho$ small enough that the error can be made at most $1/m^2$ by increasing $n$. The constants for the row estimates are independent of $\rho$ once $n$ is sufficiently large. The earlier groups and the target disk are compact when each next group is chosen.

More explicitly, let $M$ be the matrix of interactions on the unit disks, omitting each self term, and $Q_0$ the sum into $B_R$. As in that proof, the same-group row bound is $D/m$, each later-group bound $B/m$ and the total of earlier groups can be made smaller than $e^{-4B}/(4m)$. These bounds hold also for the derivatives with enlarged $D,B$ independent of $m$. The norm with group weight $e^{4Bs/m}$ at group $s$ gives a uniformly bounded inverse of $I-M$ for $m\ge4D$. The inverse and its first derivatives are bounded also in the unweighted norm, by differentiating the inverse. The correction is $Q_0(I-M)^{-1}f$. For each prescribed wave $P_j$, $\|MP_j\|_{C^1_y}=O(1/m)$ by the group approximation and by taking the target corrections and their derivatives small on the later unit disks, possible by decay of the smooth plane wave integrals. The error relative to $Q_0P_j$ is therefore $O(1/m)$ in $C^1_y$. An outgoing input is uniformly small on the unit disks by taking the first radius large. These choices give (3). For fixed $\rho$ the bumps are arbitrarily small in sup norm by further increasing the group radii. All bounds concern a finite construction.

## 2. Four radial controls at each large angular order

In addition to the distant potential use the layer $c<r<c+1$ with
$$
             g(r)=(r-c)^2(c+1-r)^2
$$
there and zero elsewhere. Choose $c$ as large as desired so the Wronskian of the four functions
$$
                      r^{-j}Z_{|j|}(r),\qquad j=1,-1,20,-20,         \tag{4}
$$
is nonzero at $c$. These analytic functions are independent by the fixed-order large-radius Bessel asymptotics. In any relation the term with largest power $r^{-j-1/2}$ is isolated on a sequence of maxima of its leading sinusoid. Remove it and repeat. Independent analytic functions have nonidentically zero Wronskian, as is seen by choosing a basis of distinct leading Taylor orders at an interior point. Fix $R>4(c+1)$.

For integer $s\ge0$ use the norm
$$
        \|f\|_s=\sum_{n\in\mathbb Z}(1+|n|)^s
                      \sup_{c<r<c+1}|f_n(r)|
$$
on angular Fourier series with continuous radial coefficients, using $e^{in\theta}$. It is a product norm in the sense that $\|fh\|_s\le\|f\|_s\|h\|_s$. For a pair sum the two norms. Write $t=r-c$ on the layer. In a regular input pair the low coefficients will mean the coefficients of $\phi_{\ell+j}$ for $|\ell|\le N$ in row $j=1,20$, where $N>20$ is a sufficiently large fixed integer. Use $L(y)$ from Section 1 to specify **all** these complex coefficients independently, using their real and imaginary parts for $y$.

We first solve a linear equation. Given a pair $e$ regular Helmholtz on $\overline B_R$ and a pair $F$ on the layer, find $y$, a real $q$ with only frequencies $|\ell|>N$, and $W$ such that
$$
 W=e+L(y)-\mathcal G\{g(q V+F)\},\qquad W=0\ \text{in } B_c .         \tag{5}
$$
Here $qV$ means the same scalar times both rows. If $\|F/t^3\|_s$ is finite we can do so by a bounded real linear map with
$$
    |y|+\|q\|_s+\|W/t^3\|_s
              \le C_s(\|e\|_{\overline B_R}+\|F/t^3\|_s).          \tag{6}
$$
More generally if only $\|F\|_{s+3}$ is finite one may replace the last term on the right by $\|F\|_{s+3}$. For $F=\beta V$ alone and $e=0$ the output has $q=0$ and norm $O_s(|\beta|)$. The map will be the same for all $s$.

To see this, append the two conjugate rows, indexed by $-1,-20$, so that the reference in every row is $Z_{|j|}e^{ij\theta}$. The Green kernel uses $H^{(1)}$ for positive rows and $H^{(2)}$ for negative ones with conjugated prefactor. For each $\ell>N$ impose (5) at the four angular orders $n=\ell+j$. By the circular addition formula the coefficient of $\phi_n$ in the convolution equals
$$
    \gamma_j\int_c^{c+1} H^{(\pm)}_n(r)g(r)
                  [q_\ell(r) Z_{|j|}(r)+F_{j,n}(r)]\, r\,dr ,
       \qquad \gamma_j=\operatorname{sign}(j)i\pi/2.                \tag{7}
$$
Here $F_{j,n}$ is the angular coefficient in row $j$, and $H^{(\pm)}$ denotes the specified Hankel kind. One obtains the formula also by solving each radial equation with the regular and outgoing or incoming fundamental solutions and their Wronskian. Divide the equations by $\gamma_j H^{(\pm)}_n(c)$. The negative values of $\ell$ then follow by conjugation if $q_{-\ell}=\bar q_\ell$.

Choose a smooth nonnegative bump $\chi$ supported in $(1,2)$ positive on a subinterval. Set
$$
 q_\ell(r)=\sum_{m=0}^3 u_{\ell m}\,\chi(\ell t)(\ell t)^m .
$$
The resulting four by four matrix has inverse bounded by $C\ell^6$. To prove this, factor $(c/r)^\ell$ from the divided Hankel kernel and put
$$
       f_{\ell j}(r)=(r/c)^\ell
                \frac{H^{(\pm)}_{\ell+j}(r)}{H^{(\pm)}_{\ell+j}(c)}
                     Z_{|j|}(r).
$$
These functions converge with four derivatives on the layer to $(c/r)^j Z_{|j|}(r)$. Indeed the fixed-argument expansion of $H_n^{(1,2)}(r)$ after removing its constant times $(2/r)^n(n-1)!$ is $1+O(1/n)$ on a complex neighborhood of the positive interval, by the [Bessel series](https://dlmf.nist.gov/10.8). Use Cauchy's estimates there. The matrix of Taylor columns of $f_{\ell j}$ through order three at $c$ thus has uniformly bounded inverse by (4). Apply this inverse on the left. In the variable $u=\ell t$, the four transformed rows of the vector of functions are $(u/\ell)^i+O(\ell^{-4})$, $0\le i\le3$. Multiply row $i$ of the transformed integral matrix by $\ell^{3+i}$. The limit is
$$
       \left(c\int_1^2 e^{-u/c}u^{2+i+m}\chi(u)\,du\right)_{i,m=0}^3,
$$
positive definite by the polynomial square integral. This proves the inverse estimate after fixing $N$ large enough.

The divided contribution from $e$ is exponentially small in $\ell$ times $\|e\|_{\overline B_R}$, by taking its Fourier series on $r=R/2$ and using the fixed-argument expansions of $J_n(R/2)$ and $H_n^{(\pm)}(c)$. The divided integral of $F_{j,n}$ is bounded by
$$
    C\int_0^1 e^{-\alpha\ell t}t^2|F_{j,n}(c+t)|\,dt
       \le C'\ell^{-6}\sup |F_{j,n}/t^3|
$$
for a fixed $\alpha>0$, or by $C'\ell^{-3}\sup |F_{j,n}|$. This gives the claimed bounds for $q$ by summing, since shifts of the index by at most 20 cost fixed factors. Each low equation now determines a coefficient of $L(y)$ directly, since $qV$ has no low orders. Fixed regular coefficients are bounded by the sup norm on a disk using a radius avoiding their finitely many Bessel zeros there. For the special source $\beta V$ only low coefficients occur.

## 3. Why the three powers of distance are regained

Let $f=qV+F$. We have $\|f\|_s$ bounded by the right side of (6), with the indicated variants. We show
$$
            \|W/t^3\|_s\le C_s(\|f\|_s+\|e\|_{\overline B_R}).        \tag{8}
$$
In fact the estimate works with $t^4$. For a Fourier mode of absolute order $n$, $W$ has zero value and zero radial derivative at $c$ by (5) and continuity of the Cauchy data of a volume potential. Its radial equation has right side $g f_n$, where either sign of the angular order is allowed.

For $nt\le1$ the initial value problem gives
$$
                  |W_n(c+t)|\le C t^4\sup |f_n| .
$$
Indeed scale the interval to $[0,1]$. The first and zeroth order coefficients are uniformly bounded and the scaled forcing is $O(t^4\sup|f_n|)$. This works throughout the interval for every fixed finite set of modes with an enlarged constant.

For $nt\ge1$ and $n$ large the regular term $e+L(y)$ in (5) is exactly the regular series cancelling the interior convolution, but using that term at $r>c$ would amplify its high coefficients. We detail the bound here. The contribution of the convolution at $r=c+t$ is at most
$$
 \frac Cn\sup|f_n|\int_0^1 e^{-\alpha n|t-u|}u^2\,du
                   \le C'(t^2/n^2+n^{-4})\sup|f_n|.
$$
This follows from the products of $J_n$ at the smaller radius and $H_n^{(1)}$ at the larger. The regular term at these modes is $e$, whose coefficient at $r$ is at most $C(2(c+1)/R)^n\|e\|_{\overline B_R}$, by its expansion on $R/2$. Thus the estimate with the regular term included is
$$
       \|W/t^4\|_s\le C_s(\|f\|_s+\|e\|_{\overline B_R}).            \tag{9}
$$
This proves (8), including the regular input. This proves the linear assertion. The gain near the inner edge is essential when $F$ will contain a product of an unknown coefficient with $W$.

## 4. The exact solution

Take a small number $\beta>0$. Use (3) at accuracy $\epsilon\le\beta^2$ and set
$$
                  Q=Q^{\rm far}_y+g(\beta+q).
$$
We seek the total fields $V+W$ on the layer, with $W=0$ inside. At each step of the iteration, replace the current triple $(y,q,W)$ by the output of (5) with inputs given by
$$
 \begin{aligned}
 f&=(\beta+q)(V+W),\\
 e&= B(y)-p^0-L(y)+T_y\{w^0-\mathcal G(g f)\},\\
 F&=\beta V+(\beta+q)W .
 \end{aligned}                                                      \tag{10}
$$
In the second equation the pair of outgoing fields is evaluated only outside the layer. Its outgoing norm is bounded by $C(1+\|f\|_0)$ by the kernel estimate at radii beyond $2R$. In the last equation $\beta V$ is the special low input of (6).

For any fixed $s$, on the ball of radius $M\beta$ in the norm on the left of (6), $\|e\|\le C\epsilon$ and its Lipschitz constant is $C\epsilon$, by (3). The last product in $F$ has norm after division by $t^3$ at most $(1+M)M\beta^2$ up to a fixed factor and Lipschitz constant $O_M(\beta)$. Hence choose $M$ sufficiently large, then $\beta$ sufficiently small, for a contraction into this ball. We use $s=8$ and take $\beta$ small enough for the derivative bound below one half also in the norms $s=4,0$ at the fixed point. Since the low source does not contribute to $q$, the solution has $\|q\|_8=O(\beta^2)$. Thus $Q\ge0$, and its sup norm can be made arbitrarily small. The radial series for $q$ is continuous including at $c$ by uniform summability. It is even zero at $c$ since each individual bump is supported away from it.

At the fixed point, (5) and (10) give throughout $B_R$ away from the core
$$
 V+W=B(y)+T_y\{w^0-\mathcal G(g f)\}+w^0-\mathcal G(g f).
$$
The expression on the right extends to the outside using the full far potential solution and its correction for the indicated outgoing input. It solves (1) since $g f=g(\beta+q)(V+W)$ on the layer. In $a<r<c$ it is exactly (2). Thus it is the physical solution for the smaller disk, and restriction to $r>b$ is the physical solution for the larger disk. This proves the theorem.

Two properties of this construction will be useful.

* Given any fixed large $L$ before choosing $c$, the operator $T_Q$ sending outgoing input from the center to the correction by the **whole** potential on $\overline B_L$ can be made arbitrarily small. Measure the input by its Cauchy data on a fixed circle strictly between $b$ and $L$, using the sum of the sup norms of the two traces. Indeed solve on the layer for the incident field plus its correction from the far potential, and add $-(I+T_y)\mathcal G$ applied to the layer source. Here $I$ denotes direct evaluation on the layer, and $T_y$ uses just the outgoing field outside $B_R$. This layer equation is inverted by the geometric series because $g(\beta+q)=O(\beta)$. The input is bounded on the layer and in outgoing norm by exterior Green representation. The correction on the smaller disk is $O(\beta+\epsilon)$ in the input norm.
* The two full scattered far fields of the smaller disk are complex linearly independent. Otherwise by Rellich the corresponding nonzero incident combination equals the total field throughout the open annulus between the layer and the distant bumps. There is a free path from there to infinity avoiding all the disjoint balls. In the displayed decomposition into regular and outgoing terms, the regular combination must equal the incident combination. Indeed the outgoing combination then extends regularly through the interior and vanishes. But the regular terms $B+T_y\{w^0-\mathcal G(g f)\}$ are within $O(\beta+\epsilon)$ of $p^0$ on a fixed disk. No nonzero combination of the two plane waves belongs to the span of these two circular targets, by the infinitely many high angular coefficients of any such combination. More explicitly, two consecutive sufficiently large positive angular orders give an invertible two by two Vandermonde matrix for the two distinct directions. Compactness of the unit coefficient sphere gives strict separation for sufficiently small $\beta$.

## 5. Prescribing small changes to second order

For a potential alone write $B_{Q,j}$ for the total under the prescribed plane wave, restricted to $\overline B_L$. Define
$$
                  I_j(Q)=B_{Q,j}+T_Q w_j^0 .
$$
The outgoing wave here is kept fixed. The construction gives $I_j(Q)=p_j^0$. For any two finite sums $h_j$ of the regular angular harmonics $\phi_n$, there are continuous real potentials $Q(\delta,h)\ge0$ with the same compact support bound, $Q(0,h)=Q$, such that
$$
              I_j(Q(\delta,h))=p_j^0+\delta h_j+O(\delta^3)
                          \quad\text{on }\overline B_L.             \tag{11}
$$
The parameter $\delta$ is real. The construction and estimate are continuous and uniform for $h$ in a compact subset of any fixed finite sum space. The support bound, the base potential and the radius $L$ are chosen **before** that space. Only the smallness required of $\delta$ and the error constant may depend on it.

Here are details avoiding a derivative loss in a nonlinear inverse. In (10) replace $e$ by $e-\delta h$, and $W$ on the right by $W+\delta h$ in both $f$ and $F$. We would then be prescribing the added regular term inside $B_c$. We only solve for the coefficients of degrees one and two in $\delta$, with the zeroth order already fixed. Denote the derivative of the update (10) followed by (5) in its triple at the base by $D_0$. Its norm is below one half on both spaces $s=4,0$. This follows from the contraction estimates with the coefficients evaluated at the same small base solution. The maps and derivative agree on their common domains by the fixed choice of the linear map. Dependence of the far operators on $y$ is smooth near the base by the finite support construction and bounded inverses. No uniform estimates on higher derivatives in (3) are needed.

At degree one the only source lacking the three powers of $t$ apart from the already treated base is $(\beta+q)h$. It has finite norm with $s=8$ and hence is allowed for output $s=4$ by the second version of (6). The regular forcing $-h$ is allowed on $B_R$. Solve by $(I-D_0)^{-1}$ at $s=4$. At degree two the analogous product of the first coefficient of $q$ with $h$ is allowed at $s=0$ by the same three-order loss. Products with the first coefficient of $W$ have the required $t^3$. Solve by the inverse at $s=0$. All other terms from the far operators are regular on $B_R$. These are real linear solves, so no complex differentiability in conjugate row data is needed.

Take the resulting quadratic polynomials for $y,q$ in the potential formula. Positivity persists by $|q|\le\beta/2$ at the base after shrinking $\beta$, and the far bumps remain nonnegative throughout their parameter ball. The field equations with the quadratic polynomial for $W$ now hold through order two. More explicitly, the trial field $V+\delta h+W$ on the layer solves the volume equation with fixed outgoing input $w^0$ up to $O(\delta^3)$ in sup norm. The regular part on $B_c$ equals $p^0+\delta h$ through that order by (5). The geometric series inverse for the layer from Section 4 gives the same error for the exact solution and for its regular part on $\overline B_L$. This proves (11).

**What worked.** Four radial profiles in each large positive angular order control both signed orders of both fields. The cost of three additional powers of angular order is absorbed by vanishing at the inner edge. Positivity comes from the small radial term whose first response uses only the low orders.

**Where this stops.** A continuous potential is present in the fluid. Replacing it by many small sound-soft obstacles requires a separate approximation argument, and convergence alone does not preserve either exact pattern equality.

[Checks](check_annular_control.py) evaluate the radial matrices, the scaling of their inverses, the signed harmonic convention and the powers in the estimates. The existence proof uses the Wronskian and moment matrix rather than a numerical choice of a cutoff.
