# Exponentially small second-pattern error with linearly many disks in one ball

Fix $k>0$ in the plane and two distinct prescribed incidence directions $d_1,d_2$, including opposites. Use the homogeneous sound-soft problem with connected exteriors and write $F$ for the difference of the two full complex far fields.

**Theorem.** There are positive constants $C,c,R$ fixed by these choices. Give any finite list of bounded complex linear measurements $\Lambda_i$ on $C(S^1)$. For **every sufficiently large integer $N$**, there are two different obstacles in $B_R$ of the form
$$
         A_N\cup K_N,\quad A_N\cup W_N,\qquad
                     \overline K_N\subset W_N,
$$
with
$$
 \begin{aligned}
       F(\cdot,d_1)&=0,\qquad \Lambda_i F(\cdot,d_2)=0\quad(\text{all }i),\\
                  0<\|F(\cdot,d_2)\|_\infty&\le e^{-cN}.
 \end{aligned}                                                      \tag{1}
$$
The common material consists of at most $CN$ disjoint disks of **total perimeter at most $e^{-cN}$**. The minimum distance between distinct components in either obstacle is at least $c/N$. The central walls are analytic strictly convex curves, within $e^{-cN}$ in $C^2$ of two fixed distinct concentric circles after a common translation. Their area difference and the least real Gram eigenvalue in the gap have uniform positive lower bounds as in the [fixed-ball theorem](fixed-ball-two-wave-construction.md).

The threshold in $N$ may depend on the measurements. Neither the constants nor the four ring radii below depend on them. Even without supplementary measurements this gives error exponentially small in the permitted component count with one column exact. The number of disks is unbounded as the tolerance decreases.

## 1. The finite systems used in the proof

Scale to $k=1$. We use [the fixed-ball proof](fixed-ball-two-wave-construction.md), abbreviated below as the comparison proof, for the first-wave correction and the finite measurement argument. Use the angular orders $j=1,20$ and the circular target fields $V_j=p_j^0+w_j^0=Z_j(r)e^{ij\theta}$ of [the annular control proof](positive-annular-control.md). Keep its notation $\Phi=iH_0^{(1)}/4$ for the outgoing fundamental solution at unit wavenumber, and $\phi_n=J_{|n|}(r)e^{in\theta}$. Fix $L$ large enough for the comparison proof.

Instead of discretizing the layer of the annular control proof, we use four rows of $N$ disks on four fixed circles. Choose radii
$$
               2L<r_1<r_2<r_3<r_4<P
$$
so the matrix $(r_s^{-j}Z_{|j|}(r_s))_{j,s}$ is invertible, with row labels $1,-1,20,-20$. Such radii exist by linear independence in that proof, Section 2. Here $P$ is a radius. Put $\sigma_s=P/r_s>1$. Choose a target radius $R_0>4P$.

We first use point interactions. At a center $z$ of positive mass $m$, if the incoming field there excluding its own contribution is $f(z)$, let the outgoing contribution be
$$
                -\Phi(\cdot-z)\,\frac{m}{1+i m/4}\,f(z).            \tag{2}
$$
A disk of small radius $t$ realizes exactly this monopole when
$$
                         Y_0(t)/J_0(t)=-4/m.                        \tag{3}
$$
Indeed $-J_0(t)/H_0^{(1)}(t)=-i m/(4+i m)$. The Bessel Wronskian gives strict monotonicity near zero and the logarithmic expansion gives $t=\exp(-2\pi/m+O(1))$, continuously in $m$. All higher orders will be estimated after solving the point systems. Retaining the denominator in (2) avoids an algebraic error in replacing a point by a disk.

For low angular orders $|\ell|\le l_0$ in each row $j=1,20$ let $L_j(y)$ prescribe independently the complex coefficients of $\phi_{\ell+j}$ using a real parameter vector $y$. We fix the sufficiently large integer $l_0>20$ below before choosing the far auxiliary system. Use (3) of the annular control proof for targets $p_j^0+L_j(y)$ on $B_{R_0}$, for $y$ in the unit ball. This gives smooth nonnegative far potentials supported in disjoint balls outside $\overline B_{2R_0}$ and affine in $y$. They may be approximated by far points with a total count $O(N)$, mutual separation at least $c_0/\sqrt N$, masses at most $C_0/N$, and locations in a fixed compact region separated from $\overline B_{R_0}$. For the system of **far points alone** write $B_j(y)$ for the regular field from the original plane wave including the far scattering, and $T_y$ for the correction for outgoing input, both on $\overline B_{R_0}$. We suppress $N$ here. For any small $\epsilon>0$ fixed before taking $N$ large we have
$$
      \|B_j-p_j^0-L_j\|_{C^1_y}+\|T_y\|_{C^1_y}\le\epsilon.          \tag{4}
$$
Use the sup norm for regular fields and the outgoing norm of Section 1 of the annular control proof.

For detail, take a fixed grid region around the far supports with cell side $\rho\asymp1/\sqrt N$, e.g. by subdividing fixed squares into $\lceil\sqrt N\rceil$ parts per side. Use masses $\rho^2(Q_y^{\rm far}(z)+\rho)$ at the centers. Section 3 of the comparison proof gives uniformly bounded inverses and uniform convergence on the target. Replacing $m$ there by $m/(1+i m/4)$ changes the matrix in maximum row norm by $O(1/N)$, also after one $y$ derivative, since the masses and their derivatives are $O(1/N)$ and the absolute kernel row sums with weights $\rho^2$ are bounded. To see convergence for the derivatives, differentiate the equation. The new right side is the derivative of the kernel matrix applied with a minus sign to the undifferentiated solution. The same Riemann sum estimate applies with density $\partial_y Q_y^{\rm far}$, using the already proved convergence and uniform bounds. Apply the same inverse and evaluation estimate again. This is uniform on unit outgoing inputs by compactness on the separated far region. Choose the continuous control first with accuracy $\epsilon/2$. This proves (4) for all large $N$, and convergence to the far-potential operators also for **every** incidence uniformly in direction.

## 2. Uniform estimates on the four rows

On circle $s$ put points $x_{sp}=r_s e^{2\pi i p/N}$, $0\le p<N$, with masses
$$
                m_{sp}=\frac{\beta+q_s(2\pi p/N)}{N},              \tag{5}
$$
where $\beta>0$ will be fixed small. The functions $q_s$ are real trigonometric polynomials supported on $l_0<|\ell|\le M=\lfloor N/4\rfloor$. For values on the grid use the cyclic Fourier norm
$$
 \|v_s\|_s=\sum_{l\bmod N}\sigma_s^{|l|_N}|\widehat v_s(l)|,\qquad
      |l|_N=\min_{a\in\mathbb Z}|l+aN|.
$$
The transform uses $1/N$ in the forward sum and the exponential with negative sign. Sum these norms over rows and incidences. This is an algebra estimate with product constant one by the triangle inequality on the cyclic group. In particular we require $\|q\|\le\beta/2$, so every mass is positive. Write
$$
        d_s=\frac{\beta+q_s}{1+i(\beta+q_s)/(4N)}
$$
on the grid. Its norm is $O(\beta)$, the difference from $\beta+q_s$ has norm $O(\beta^2/N)$, and the latter difference has Lipschitz constant $O(\beta/N)$ by the geometric series.

Define $\mathcal P v=\sum_{s,p}\Phi(\cdot-x_{sp}) v_s(p)/N$. On the rows omit a point's self term, writing $\mathcal P_{\rm row}$ for this operation. We record four bounds independent of $N$.

1. Sampling a regular field on $B_{R_0}$ on the rows costs at most a constant times its sup norm in the cyclic norm. Expand on the circle $R_0/2$. The coefficients at $r_s$ are bounded at large absolute order $n$ by $C(2r_s/R_0)^n$ times that norm by the Bessel series. At fixed orders use radii avoiding zeros. Folding the Fourier series onto the grid does not increase the weighted sum.
2. $\mathcal P_{\rm row}$ is bounded in these norms. On a single circle the multiplier is bounded by the average absolute kernel off the diagonal, uniformly bounded since $N^{-1}\sum_{p=1}^{N-1}(1+|\log\sin(\pi p/N)|)$ is bounded. Between distinct circles the kernel Fourier coefficients at integer $l$ are $(i/4)J_{|l|}(r_{\min}) H_{|l|}^{(1)}(r_{\max})$, bounded by $C(r_{\min}/r_{\max})^{|l|}/(1+|l|)$. After summation over each residue class the bound $C(r_{\min}/r_{\max})^{|l|_N}$ suffices. From source $s$ to target $t$ the weight ratio is $(r_s/r_t)^{|l|_N}$, which the kernel bound absorbs in either direction.
3. The outgoing norm of $\mathcal P v$ outside $2R_0$ is at most $C\|v\|$ by the separated kernel bound.
4. Inside the rows the coefficient of $\phi_n$ in $\mathcal P v$ is
$$
            \frac i4\sum_s H_{|n|}^{(1)}(r_s)\widehat v_s(n).        \tag{6}
$$
For $n=\ell+j$, $l_0<\ell\le M$, the sum over $\ell$ of its absolute values **after division by $H_n^{(1)}(P)$** is bounded by $C\|v\|$. Indeed the Hankel ratio is bounded by $C\sigma_s^{\ell+j}$ and these $n$ do not fold for large $N$. The same assertions hold for conjugated data with incoming kernel. Regular fields from $B_{R_0}$ also have bounded coefficient sum after this division, by the expansion in item 1 and $R_0/2>P$. Fixed low coefficients are bounded without division.

For input from the prescribed plane wave and the fixed central outgoing $w_j^0$, write $u_j$ for the values incident on the rows excluding each self term. Eliminating the far points gives exactly
$$
 u_j=(B_j+w_j^0+T_y w_j^0)_{\rm row}
                  -\mathcal P_{\rm row}(d u_j)
                  -(T_y\mathcal P(d u_j))_{\rm row}.              \tag{7}
$$
Products are taken on each circle. By the four bounds this is a contraction for small $\beta$. It is also a contraction in ordinary maximum norm, by summing the absolute kernels. In the cyclic norms, for small $y$,
$$
     \|u_j-V_j|_{\rm row}\|\le C(|y|+\epsilon+\beta).
$$
The dependence on $(y,q)$ is Lipschitz with constant $C$ independent of $N,\epsilon,\beta$ once the radii and $l_0$ are fixed. This follows by subtraction in (7) using (4). The constants here use (4) on the two chosen incidences and on outgoing inputs, without a bound on the far point matrix inverse independent of $\epsilon$.

## 3. Exact control of a growing band

Let $h$ range over a compact subset of any fixed finite sum space of the $\phi_n$. Set $h_1=0,h_{20}=h$. We will prescribe, for small $\delta\ge0$, all relative orders $|\ell|\le M$ of the regular input to the center with $w_j^0$ fixed. The desired coefficients are those of $p_j^0+\delta h_j$. Thus the required vector of coefficients is zero in that range for
$$
  B_j-p_j^0 + T_y w_j^0 -(I+T_y)\mathcal P(d u_j)-\delta h_j.       \tag{8}
$$
The $I$ term means evaluation inside the rows. Write the positive high equations using $n=\ell+j$, $l_0<\ell\le M$, in the four rows $j=1,-1,20,-20$, adjoining the conjugates of the original fields in the negative rows. This includes all negative relative orders by conjugation. Divide each high equation by $\gamma_j H_n^{(\pm)}(P)$ with $\gamma_j=\operatorname{sign}(j)i/4$, using the second kind for negative rows. Use the sum of absolute values of these normalized coefficients and of the original finitely many low coefficients for the data norm.

Consider the following linear part in the unknowns $y$ and $\sigma_s^\ell\widehat q_s(\ell)$, $l_0<\ell\le M$. On the low orders take $L(y)$. On the high orders take the negative of the matrix
$$
      \left(\sigma_s^{-\ell}
        \frac{H_{\ell+j}^{(\pm)}(r_s)}{H_{\ell+j}^{(\pm)}(P)}
                       Z_{|j|}(r_s)\right)_{j,s} .                 \tag{9}
$$
These are precisely the contributions of the direct term $\mathcal P(q V)$. There is no low contribution from that term, since $\widehat q_s$ has no low frequencies and no retained frequency folds. The contribution $\mathcal P(\beta V)$ is purely low among retained orders. By the fixed-radius Hankel asymptotic the limit of (9) as $\ell\to\infty$ is $(\sigma_s^j Z_{|j|}(r_s))_{j,s}$, invertible by the choice of radii. Fix $l_0$ so all subsequent inverses are bounded by twice the norm of this inverse. The full linear map has bounded inverse independent of $N$ in the indicated data norm and $|y|+\|q\|$ on unknowns. The complex high coefficients of $q_s$ are free, with their negatives filled by conjugation.

For precision, fix a large constant $D$ and restrict to
$$
                 |y|\le D\beta,\qquad \|q\|\le \beta/2 .
$$
Subtract the stated linear part from (8). The remaining terms other than $-\mathcal P(\beta V)$ and $-\delta h_j$ have norm $O_D(\epsilon+\beta^2)$ and Lipschitz constant $O_D(\epsilon+\beta)$ in the unknowns. Indeed for the direct term use
$$
 d u-(\beta+q)V=d(u-V)+(d-\beta-q)V
$$
on the grid and (7). For the returned terms use (4) and items 1–4. Thus apply the negative inverse linear map to the remaining terms to update the unknowns. First choose $D$ large enough for the low contribution of $\mathcal P(\beta V)$, then $\beta$ sufficiently small, $\epsilon\le\beta^2$, and $\delta$ so small that $\delta h$ in data norm is at most $\beta^2$. The last choice is uniform on the compact set and all large $N$. The update maps the product into itself and is a contraction for $|y|+\|q\|$. In particular the solution is continuous in $h$. Its distance to the solution for $\delta=0$ is $O_h(\delta)$ uniformly on the compact set, with a constant allowed to depend on the sum space and compact set.

Take $N$ large enough that $\delta h$ has no orders outside the prescribed band. The omitted orders of the regular input on $\overline B_L$ are bounded by $C e^{-c_1 N}$ with $c_1>0$ independent of $h$. Indeed the regular terms from $B_{R_0}$ give a geometric tail. In (6) the unweighted grid coefficients are uniformly bounded, even after arbitrary folding, and multiplication by $J_{|n|}(r)$ for $r\le L$ gives a bound $C(L/r_1)^{|n|}$ for large $|n|$. Thus we have exponential accuracy on the central disk in the point model.

## 4. Actual disks and the limiting auxiliary system

Use (3) at **every** point, including the far mesh. Their count is $O(N)$ and all masses are at most $C/N$, so the total perimeter is $O(e^{-c_2N})$ for some $c_2>0$. The point positions have minimum separation at least $c_3/N$. All constants may depend on the previously fixed geometry and preparation tolerance.

The exact disk responses at the center differ from the point responses by $O(e^{-c_4 N})$ in the regular field norm, uniformly over plane waves and in operator norm on outgoing inputs from the center. To verify this, the far point subsystem has bounded inverse in maximum norm by Section 1. The couplings between far mesh and rows have bounded maximum row sums by separation and bounded total mass. Eliminating the far points gives exactly the operator on the right of (7) for the interactions on the rows. Its norm is below one half in maximum norm for small $\beta$, so the whole point system has bounded inverse independently of $N$.

Use the incident field spaces on disks of radius $c_3/(4N)$ at the centers as in Section 3 of the comparison proof. Lifting the point system to functions there is bounded. Indeed the operator taking values to the sums of their monopoles on other small disks is bounded by the same absolute kernel estimates for the grid and rows, valid also a quarter separation away from the centers. Its composition with center evaluation in reverse order is the point interaction matrix. Thus the identity for $(I+JE)^{-1}$ in that proof gives a bounded inverse on these spaces. The remaining terms in the single-disk series have operator norm at most $C N^2 t_i^2$ per disk by (10) of the comparison proof with input radius $c_3/(4N)$, since the monopole is now **exact**. Summing and applying the inverse perturbation bound proves the exponential estimate, also on $\overline B_L$ by the separated kernels. Dependence on the controls is continuous. Write $A_N$ for this disk system and $B_e^N,T^N$ for its total regular field and return operator as in the comparison proof. Sections 2–3 give, for some fixed $\gamma>0$,
$$
  B_{d_i}^N+T^N w_j^0-p_j^0
          =\delta h_j+O_X(e^{-\gamma N})
                \quad ((i,j)=(1,1),(2,20)).                      \tag{10}
$$

We describe the limit of these systems, needed to choose a finite set of controls independent of $N$. For $\delta=0$ it consists of the far potential of Section 1 and four circles with continuous real densities. A circle of radius $r_s$ contributes the outgoing correction
$$
   -\int_0^{2\pi}\Phi(\cdot-r_s e^{it})
          (\beta+q_s(t))\,u_s(t)\,\frac{dt}{2\pi},                 \tag{11}
$$
where $u_s$ is the continuous total field on that circle. The trace is continuous through the circle. Its derivative in the increasing radial direction has outer value minus inner value equal to $(\beta+q_s)u_s/(2\pi r_s)$, by the single-layer jump or the distributional equation. This background preserves the bilinear Green identity and is real. It has unique continuation in the sense needed here. At each circle zero Cauchy data on one side give zero Cauchy data on the other, and the far potential has ordinary unique continuation.

We justify convergence without assuming a rate for this step.

* Along any subsequence the bounded $y$ and the profiles $q_s$ have a further subsequence converging in parameters and uniformly on the circles, since their weighted sums are bounded with $\sigma_s>1$. The limits obey the same weighted norm bound by finite partial sums and have no low orders.
* For fixed limiting profiles the point equations converge to the integral equations with (11). For a compact family of continuous densities, the equal grid sums at the row nodes converge uniformly to the traces, omitting the self point. Indeed terms within arc distance $\eta$ have total absolute bound $C\eta(1+|\log\eta|)$ for grid spacings below $\eta$, by summing the logarithms. Away from this arc use uniform continuity. The factors $d_s$ converge uniformly to $\beta+q_s$. All other kernels between distinct supports are smooth. The limiting equations on the circles are contractions in sup norm by the same kernel bounds as (7). Sampling their solution gives residual $o(1)$ in maximum norm in (7), by the far operator convergence and uniform quadrature. Thus (7) converges on the grids. This holds also for the background without $w_j^0$, uniformly for incident direction $e$, and in operator norm on central outgoing inputs, since their restrictions have compact closure on the separated supports. It follows that $B^N_e,T^N$ converge along this subsequence, using also the exponentially small disk replacement error.
* Every fixed coefficient in (8) passes to its limit by this convergence. The limiting equations have a unique solution for $y,q$ in the stated ball. Indeed repeat Sections 2–3 on all integer Fourier orders, with ordinary weighted sums, no folding, $d_s=\beta+q_s$, the integrals (11) and the limiting far operators. The row estimates are identical from the kernel coefficients, and the diagonal linear part uses precisely (9) at every $\ell>l_0$. The same contraction proof applies, enlarging the fixed constants in advance to cover both cases. The limiting solution of (7) used here agrees with the continuous one by uniqueness in sup norm. This proves convergence of the whole sequence.

Consequently the limits, denoted by $B_e^*,T^*$, are independent of the compact polynomial family. The same limits hold as $\delta\to0$, $N\to\infty$, uniformly in that family by the uniform $O_h(\delta)$ control variation and the same subsequence argument. The return operator is arbitrarily small by the smallness of $\beta,\epsilon$ as in the annular control proof. For example an outgoing input from the center has bounded samples on the rows by its reporting Cauchy norm, and its radiation back from the rows is $O(\beta)$ in sup norm on $\overline B_L$ by (7) in maximum norm.

## 5. Exact finite measurements

At the limit (10) holds with zero right side. Hence the two fields coincide with the two circular targets between the core and the first row. Their far fields are independent by the free annulus argument of Section 4 of the annular control proof. In detail, outside the four circles and before the far potential the regular part is within $O(\beta+\epsilon)$ of $p^0$ on the fixed central disk by (4), (7) and the bounded outgoing norm of the ring corrections. If a scattered combination vanished, continuation from infinity avoiding the disjoint distant supports would identify the total with the incident combination in this open annulus. Its regular part would then be that plane wave combination, impossible by two consecutive high angular coefficients for sufficiently small fixed $\beta,\epsilon$. Indeed, fix consecutive orders above $20$ and normalize the vector of combination coefficients to length one. On those orders the incident coefficient matrix is a diagonal rescaling of a two-by-two Vandermonde matrix at the two distinct unit complex numbers representing the negative incident angles. Its smallest singular value is positive, whereas both coefficients of the regular part are $O(\beta+\epsilon)$ by the fixed-order coefficient bounds.

Apply Sections 1–2 of the comparison proof with $B_e^*,T^*$ as the reference background. The argument uses the common real equation, Green's identity, continuation, the four independent annular fields and independence of their far fields, all verified above. It yields a translation of length less than one, measurement basis and compact ball of polynomials $h(z)$ satisfying (6)–(8) there. Take
$$
                       \delta=e^{-\gamma N/4}
$$
in (10) with this family. Its size requirement in Section 3 now holds for every sufficiently large $N$. The first regular input error is $O_X(\delta^4)$ and the second is $\delta h(z)+O_X(\delta^4)$. The first-wave fixed point in Section 4 of the comparison proof therefore produces analytic walls $O(\delta^4)$ from the circles in $C^2$, continuously in $z$, with identical full first patterns. The second-pattern equations (12) of that proof tend uniformly to the identity in $z$ after the linear and quadratic normalizations. Only convergence of the background operators, without a rate, is needed in those terms since the exact small input errors are already in (10). Brouwer's theorem gives the required zero. The outgoing difference divided by $\delta$ remains bounded away from zero on the reporting circle, while (3) of the comparison proof bounds the far error by $C_h\delta$. The same continuation argument there proves strict nonidentity of the second pattern.

Choose $c$ smaller than $\gamma/4$ and than the other positive constants in the perimeter and separation estimates, decreasing it once for scaling by $k$. All prefactors depending on the measurements can be absorbed by increasing the threshold in $N$. The supports, translation bound and central geometry give the remaining claims.

**What worked.** The four radii give four independent columns with a uniform inverse after weighting each row by its own radius. The decay for transfer between two radii is exactly enough for the corresponding weights. The monopole is matched before discarding the higher orders, preserving the exponential accuracy for real disks.

**Where this stops.** The argument controls only finitely many orders on each grid. The complete second pattern in (1) is different. The limiting circles carry transmitting layers and the far region carries a potential, so the limiting construction does not give an admissible homogeneous counterexample.

[Checks](check_four_rows.py) test the four angular columns, the cyclic weights, the monopole correction and the inter-row estimates. A trial bound of 2 on $(1+n)(46/40)^n|J_n(40)H_n^{(1)}(46)|$ already fails at $n=80$, where the value is about 2.206. The proof uses a radius-dependent constant. The check instead follows the scaled product toward its large-order limit.
