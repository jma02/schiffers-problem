# One prescribed wave on planar walls with Hölder continuous second derivatives

Let $\mathcal K$ be a compact family of bounded nonempty planar sound-soft obstacles with $C^2$ boundary and connected exterior. Use $C^2$ convergence of regular boundary parametrizations as in the [distribution theorem](distributed-nonanalytic-points.md). Fix $0<k_-\le k_+<\infty$. On the true wall write $A$ for the set of real analytic points, $\Sigma=\partial D\setminus A$, and $T$ for the set of points having **no** $C^{2,\alpha}$ wall neighborhood for any $0<\alpha<1$. Length means arclength.

**Theorem.** There is an $\ell>0$ depending only on $\mathcal K$ and the frequency interval with the following property. Suppose $D\in\mathcal K$, $k_-\le k\le k_+$ and $d\in S^1$. If a distinct bounded admissible $C^2$ sound-soft competitor $D'$ with connected exterior satisfies
$$
       u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                             \qquad(\hat x\in S^1),
$$
then some open wall arc $I$ of length at least $\ell$ satisfies
$$
               I\subset\overline A,\qquad |I\setminus(A\cup T)|=0.       \tag{1}
$$

In particular if the true wall is locally $C^{2,\alpha}$ off a null set, **one prescribed direction suffices whenever $|A|<\ell$**, even if $A$ is dense. It also suffices that every arc of length $\ell$ contain a positive length of nonanalytic points outside $T$. Both criteria apply to any two prescribed directions, including opposite directions. There is no uniform bound required on Hölder norms or lower bound on the exponents, and the competitors have no size or component count restriction. As usual the compact-family assertion gives a threshold on some $C^2$ neighborhood of any fixed admissible true obstacle, by applying it to a purported counterexample sequence and its limit.

The [earlier one-wave argument](one-wave-with-short-dense-analytic-arcs.md) allowed dense analytic arcs on smooth walls. For general $C^2$ walls the [distribution theorem](distributed-nonanalytic-points.md) gave the first inclusion in (1). Here we recover expansions to every order at a particular accumulation point starting with only two derivatives with Hölder continuity of the second. In the last uniqueness step the errors can have uncontrolled derivatives above order two.

## 1. The regular contact calculation

Write $E$ for the true fluid and $E^*=\{\bar z:z\in E\}$. Complexify the two real quadratures of the total field in the independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$, writing $V$ for the resulting column. Thus $V_{zw}=-pV$ with $p=k^2/4$. On an interval of wall of class $C^{2,\alpha}$ suppose that a common zero graph $w=B_a(z)$ exists in the fluid up to the interval on a fixed determination. Use the physical determination at $(z,\bar z)$ and realize the arriving determination by a path in the second coordinate to the free value $B_a(z)\in E^*$, as in [matching orders](matching-orders-at-a-wall.md). Suppose throughout the interval that
$$
 q^a=V_z(z,\bar z)\ne0,\qquad R^a=V_w(z,B_a(z))\ne0,\qquad B_a'\ne0,
                 \qquad \det(R^a,(R^a)')\ne0 .                        \tag{2}
$$
Here the primes are complex derivatives from the fluid side.

**Local claim.** Such an interval contains no point of $\Sigma''$, where primes on sets denote successive sets of accumulation points relative to the wall.

We record the regularity used below. Work on smaller patches and decrease the positive Hölder exponent if necessary. The physical solutions are $C^{2,\alpha}$ by boundary Schauder estimates. On the physical edge $V_z$ equals the physical Wirtinger derivative and $V_{zz}$ is obtained by differentiating $V_z$ tangentially and dividing by the $z$ velocity, since $V_{zw}=0$ there. Equivalently, start with the continuous first derivatives on the product patches from [the wall argument](../scratchpad2/finite-wall-free-characteristic.md). Write
$$
          V_z(z,0)=V_z(z,\bar z)+p\int_0^{\bar z}V(z,v)\,dv
$$
on the edge after centering at the point in question. The integral is $C^{1,\alpha}$ there by the mixed equation and the continuous first derivatives (the derivative of the integral uses $V_z$, whose variation from its physical value is an integral of $V$). The holomorphic function on the left therefore has $C^{1,\alpha}$ regularity up to a smaller edge by local harmonic boundary regularity. Integrating $V_{zw}=-pV$ along the fixed path gives $C^{2,\alpha}$ regularity in $z$ near the remote pair, also with any fixed number of $w$ derivatives on a smaller remote disk by Cauchy's formula. The simple root formula gives the same regularity for $B_a$.

At every nonanalytic point of this interval the [matching-orders theorem](matching-orders-at-a-wall.md) gives
$$
          V_z(z,B_a(z))=U_a(z)q^a(z),\qquad U_a(z)\ne0 .              \tag{3}
$$
Indeed both smallest orders are one and the graph has nonzero derivative. Equality of the orders for all row combinations forces equality of the kernels of the two derivative columns viewed as linear functionals. Use $V_z(z,B_a)=-B_a'R^a$. Locally define $U_a$ throughout the interval by the quotient in one fixed nonvanishing row.

Fix a point of $\Sigma'$ in the interval, translated and rotated to $0$ with tangent horizontal and fluid above. Put $b=B_a(0)\ne0$. Take two independent real row combinations with $q^a_1(0)\ne0$, $q^a_2(0)=0$. This is possible since the physical gradients are normal to the wall. Equation (3) and (2) give $R^a_1(0)\ne0$, $R^a_2(0)=0$ and $(R^a_2/R^a_1)'(0)\ne0$. In fact the physical orders are one and two by matching orders, since $(R^a_2)'(0)=B_a'(0)V_{2,ww}(0,b)\ne0$.

Choose a regular conformal chart $z=Z(t)$ from an upper half-disk to the fluid, $Z(0)=0$, $Z'(0)=1$, of class $C^{2,\alpha}$ up to the diameter by conformal boundary regularity. We use real $t$ on that diameter, $x=\Re Z(t)$ and $y=\Im Z(t)$. All estimates below on the edge use $|t|\asymp |x|\asymp |z|$.

## 2. Analytic comparison fields

Suppose a holomorphic germ $B$ satisfies
$$
                   \Delta=B_a(z)-B(z)=O(|t|^s),\qquad s\ge 2+\alpha.   \tag{4}
$$
Initially take the quadratic Taylor polynomial in $z$. It exists by the stated boundary regularity and the chain rule. Use the comparison construction of [the convergence proof](convergence-when-all-derivative-ratios-agree.md), equations (3) and (4) there. More explicitly, for each row take $f_i(w)=V_i(0,w)$ on the chosen path and solve
$$
 Y_i(z,w)=f_i(w)-f_i(B(z))-p\int_{B(z)}^w\int_0^z Y_i(u,v)\,du\,dv .
$$
This is analytic near $(0,b)$ and $Y_i(z,0)$ is analytic in $z$. The fixed part of the path uses continuous axis values, and the moving end lies in an analytic disk. Iteration converges for small $z$ by the bounded path length. Let $P_i$ solve the mixed equation at the physical pair with axis values $Y_i(z,0)$ and their reflected conjugates. It is analytic there and real on the physical plane. In expressions with arguments $(x,y)$ we evaluate $P_i$ on this real plane.

Put $W_i=V_i-Y_i$ on the path, $H_i(z)=W_i(z,B(z))$, and $F=H_1$. As in [the flat-error proof](excluding-agreement-to-every-order.md), equations (3) and (4), we have
$$
 \begin{aligned}
 W_i(z,w)&=H_i(z)+\int_0^z K(z,w,u)H_i(u)\,du,\qquad K(z,w,z)=p(B(z)-w),\\
 0&=P_i(x,y)+2\Re W_i(z,\bar z) .                                     \tag{5}
 \end{aligned}
$$
The kernel is analytic, including along the path, and the integrals can be taken along the wall. The first identity follows by integrating the mixed equation with zero data at $z=0$ and trace $H_i$ on $B$. For the second, the physical field difference has the two axes of $W_i$ and its reflected conjugate, respectively. In particular $W_i(z,\bar z)$ uses the kernel extension in (5).

Let
$$
 R_i(z)=Y_{i,w}(z,B(z)),\qquad c(z)=R_2(z)/R_1(z).
$$
We have $R(0)=R^a(0)$, $c(0)=0$, $c'(0)=(R^a_2/R^a_1)'(0)\ne0$ by the mixed equation. Taylor expansion at $B$ gives
$$
 H_i=-R_i\Delta+N_i,\qquad
 N_i=-\Delta^2\int_0^1(1-v)Y_{i,ww}(z,B+v\Delta)\,dv
           -\Delta\int_0^1 W_{i,w}(z,B+v\Delta)\,dv .                 \tag{6}
$$
In particular $H_i=O(|t|^s)$ directly by evaluating $V_i$ at $B$ and $B_a$. By (5), $W_{i,w}$ is an integral of $H_i$ with kernel $K_w$. Thus $N_i=O(|t|^{2s})$ and
$$
               H_2=cF+N,\qquad N=N_2-cN_1 .
$$

The first reference field has nonzero vertical derivative at $0$ by (5), (6) and the choice of the first row. Let $y=\phi(x)$ be its analytic zero arc, $\rho=y-\phi(x)$ on the actual wall, and define
$$
          r(x)=P_{2,y}(x,\phi(x))/P_{1,y}(x,\phi(x)),\qquad
          L(x)=P_2(x,\phi(x)).
$$
Then $\rho=O(|t|^s)$ by the first trace, and $r(0)=0$. Subtract $r$ times the first trace in (5) from the second. The terms linear in $\rho$ cancel. Since $H_2=O(|t|^{s+1})$, we have $L=O(|x|^{s+1})$.

We need the following higher order agreement, with $m=\lceil s\rceil$,
$$
           c(x+i\phi(x))-r(x)=O(|x|^m).                               \tag{7}
$$
Here we use the sequence of nonanalytic points tending to $0$. On the actual edge put $c_a=R_2^a/R_1^a$. By (5), (6) we have $c_a-c=O(|t|^s)$. Compare the two differences
$$
 D_i^a=V_{i,z}(z,B_a)-q_i^a,\qquad
 D_i^0=Y_{i,z}(z,B)-P_{i,z}(z,\bar z).
$$
They differ by $O(|t|^s)$. Indeed the shift from $B_a$ to $B$ costs this much. In the difference $W_{i,z}(z,B)-W_{i,z}(z,\bar z)$ the terms $H_i'(z)$ cancel exactly by (5), leaving bounded multiples of $H_i$ and integrals of it. The derivative from the reflected conjugate at the physical pair uses $W_{i,w}$, also an integral. This avoids differentiating an error of order $s$.

On the sequence, (3) implies $D_2^a-c_a D_1^a=0$. The analytic remote derivatives are $Y_{i,z}(z,B)=-B'R_i$. It follows that $P_{2,z}-cP_{1,z}=O(|t|^s)$ there. Moving to the reference wall costs $O(|t|^s)$. On that wall $P_{2,z}-rP_{1,z}=L'(x)/2$ by the chain rule. Analyticity of $L$ gives $L'=O(|x|^m)$. Since $P_{1,z}$ is nonzero and the left side of (7) is analytic in $x$, the sequence estimate proves (7).

## 3. Gaining powers with two differentiations

Suppressing composition with $Z$, write
$$
 (\mathcal I h)(t)=\int_0^t K(Z(t),\overline{Z(t)},Z(v))Z'(v)h(v)\,dv .
$$
The subtracted trace above is exactly
$$
 \begin{aligned}
 -L(x)/2={}&\Re\int_0^t M(t,v)F(v)\,dv+\mathcal E(t),\\
 M(t,v)={}&[c(Z(v))-c(Z(t))]K(Z(t),\overline{Z(t)},Z(v))Z'(v),\\
 \mathcal E={}&\Re\big[(c(Z(t))-r(x))(F+\mathcal I F)+N+\mathcal I N\big]
                         +\rho^2 J(t),                               \tag{8}
 \end{aligned}
$$
where $J$ is the bounded $C^2$ Taylor remainder coefficient of the physical fields. Since $M(t,t)=0$, differentiating the integral twice gives
$$
  M_t(t,t)F(t)+\int_0^t M_{tt}(t,v)F(v)\,dv,\qquad
             M_t(t,t)=-c'(Z(t))Z'(t)^2 p(B(Z(t))-\overline{Z(t)}).
                                                                        \tag{9}
$$
The kernel $M_{tt}$ is bounded and $a=M_t(0,0)=-p b c'(0)\ne0$.

We claim $|\mathcal E''(t)|\le C_s|t|^{s+\alpha}$. Every one of $\Delta,H_i,\rho$ is $C^{2,\alpha}$ and $O(|t|^s)$, so its second derivative is $O(|t|^\alpha)$ and its first derivative is $O(|t|^{(s+\alpha)/2})$. For the latter estimate use a one-sided difference of length comparable to $|t|^{(s-\alpha)/2}$ towards zero and the bound on the second derivative. The same three bounds hold for $\mathcal I F$ and the integrals of $W_{i,w}$ in (6), by (5) and differentiation at the outer endpoints. Products of two such factors obey the claimed bound after up to two derivatives, even with bounded $C^2$ coefficients. This treats (6), $N+\mathcal I N$, $\rho^2 J$ and the part of $c(Z(t))-r(x)$ proportional to $\rho$. The rest of this last coefficient is the analytic function in (7) composed with $x(t)$. Its derivatives of order $j\le2$ are $O(|t|^{m-j})$, which suffice since $m\ge s\ge 2+\alpha$.

First use (8) without derivatives. Its kernel has the factor $v-t$, (7) has order $m$, and $2s\ge s+2$, so $L(x)=O(|x|^{s+2})$. Its analytic order is at least $m+2$. Thus $L'(x)x''(t)$, the product of $x'(t)^2-1$ with $L''(x)$, and $L''(x)-L''(t)$ are all $O(|t|^{m+1})$, since $x=t+O(t^2)$. Differentiating (8) twice and using (9) now gives
$$
              \Re(aF(Z(t)))=-\tfrac12 L''(t)+O(|t|^{s+\alpha}).         \tag{10}
$$
Here $F$ again denotes the holomorphic function of $z$ and $L''$ the ordinary derivative of the analytic function of a real variable. Since $s+\alpha<m+1$, subtracting a real multiple of $t^m$ from the holomorphic function $aF(Z(t))$ gives real part $O(|t|^{s+\alpha})$ on the diameter.

Here is the elementary boundary estimate used for the remaining function. If a holomorphic function on an upper half-disk is $C^1$ on the closed patch and its real part on the diameter is $O(|t|^\lambda)$ for $\lambda>0$, it has a polynomial expansion there with error $O(|t|^\mu)$ for any noninteger $0<\mu<\lambda$. To see this, use a smooth cutoff equal to one near zero on the real part, denoting the result by $g$. Subtract the holomorphic integral $(\pi i)^{-1}\int g(v)/(v-t)\,dv$ in the upper half-disk. The difference extends by reflection since its real part vanishes. For boundary values of the integral expand the denominator through degree $\lfloor\mu\rfloor$ in $t$ on $|v|>2|t|$. The integrated remainder is $O(|t|^\mu)$ by the power bound. The omitted central portions of the coefficients times their powers are $O(|t|^\lambda)$. For the principal value near $v=t$ use Lipschitz continuity on $|v-t|<|t|^{\lambda+2}$ after subtracting $g(t)$, and the power bound on the rest of $|v|\le2|t|$. This costs at most $C|t|^\lambda(1+|\log|t||)$. The real part itself has the required bound.

Choose a noninteger $s+\alpha/3<\mu<s+2\alpha/3$. Since $F=O(|t|^s)$, the only possible term of degree below $\mu$ is a complex multiple of $t^m$. Replacing $t^m$ by $z^m$ costs $O(|t|^{m+1})$. By (6), $\Delta=-F/R_1+O(|t|^{2s})$. Adding the corresponding monomial to $B$ if necessary proves (4) with exponent $\mu$. Iteration gives expansions in $z$ to every finite order at this point. No smoothness elsewhere on the interval has been inferred.

## 4. From pointwise expansions to an analytic reference

The expansions for the graph give the physical wall expansion to every order by $\rho=O(|t|^s)$. The series are compatible as the approximation order increases. Indeed (5), (6) give $V_i(z,0)-Y_i(z,0)=O(|t|^s)$, and the analogous statements at the remote pair and for every fixed number of $w$ derivatives there. In computing first $z$ derivatives, the estimate on $H_i'$ in Section 3 loses at most half the order, which is harmless since $s$ is arbitrarily large. The same holds for $\Delta'$ and $\rho'$. Thus all the formal equations (3)–(5) of the [convergence proof](convergence-when-all-derivative-ratios-agree.md) apply. In detail, integration of the mixed equation gives its two field equations, with reflected graph given by conjugating coefficients and composing with the physical wall series. The physical trace is zero to every order. Finally (3) above holds as a formal identity with the series $U$ of $U_a$, since a first nonzero coefficient in a difference would exclude the sequence of zeros. The series can be taken in $z$ by inverting the real analytic reference parametrizations to each finite order. This reasoning uses value expansions and first derivatives only.

When $U(0)\ne1$ or $U\equiv1$ as a series, these formal solutions converge. We invoke precisely the formal convergence step in [Section 1 of the one-wave proof](one-wave-with-short-dense-analytic-arcs.md), through its equation (4) and the coefficient estimates following it. That step uses two rows, a nonzero constant term of $U$, the two distinct orders and the formal equations just verified. In the first case the local coefficient $1-1/U$ is invertible. In the second case it vanishes identically and the two integral equations have determinant $p^2 b(1+p|b|^2/2)\ne0$. Its use of a smooth wall was to supply the formal series. We supply them by Sections 2–3 instead.

Take $B$ to be the convergent graph in either case. Then $\Delta,\rho,H_i$ vanish to every order **in value**, $L=0$, and (7) holds identically as an equality of the two analytic germs. We next prove that the actual wall coincides with this analytic reference.

## 5. A weighted estimate using only two derivatives

On $-R<t<R$ put
$$
    \|h\|_j^2=\int_{-R}^R |t|^{-2j}|h(t)|^2\,dt,\qquad
    A_0=|\Delta|+|\rho|+|H_1|+|H_2|.
$$
These norms are finite for the value errors for every integer $j\ge1$. Use the maximal average towards zero
$$
    \mathcal M h(t)=\sup_{0<l\le |t|}\frac1l\int_0^l
                          |h(t-v\,\operatorname{sgn}t)|\,dv .
$$
Then $\|\mathcal M h\|_j\le C\|h\|_j$ with $C$ independent of $j,R$. Indeed $|t|^{-j}$ can be moved inside the average as an upper bound using the weight at the inner point. Apply the usual unweighted $L^2$ maximal inequality to the weighted function extended by zero.

Equations (5), (6) imply, uniformly for small $R$,
$$
               A_0(t)\le C(|F(t)|+R\mathcal M A_0(t)).
$$
In fact the first row of (6) controls $\Delta$ since $R_1$ is a unit and the small quadratic term can be absorbed. Its second row controls $H_2$ and the first physical trace then controls $\rho$. Thus $\|A_0\|_j\le C\|F\|_j$ with constants independent of $j$.

For any one of the four value errors $h$ in $A_0$ let $\epsilon_R$ bound the suprema of the absolute values of their second derivatives on the diameter. We have $\epsilon_R\to0$ since the functions are $C^2$ with zero second derivatives at zero. Then
$$
                |h'(t)|^2\le C\epsilon_R\,\mathcal M h(t).               \tag{11}
$$
Indeed on the interval of length $l$ ending at $t$ towards zero the linear Taylor polynomial gives $|h'(t)|\le C(\mathcal M h(t)/l+\epsilon_R l)$. This uses the bound on the slope of a linear polynomial by its average absolute value divided by the length. Choose $l=(\mathcal M h(t)/\epsilon_R)^{1/2}$, permissible since $|h(v)|\le\epsilon_R |v|^2/2$. Zero cases follow directly.

In (8) now $c(Z(t))-r(x)$ is $\rho$ times a bounded $C^2$ coefficient. We claim
$$
                      \|\mathcal E''\|_j\le o_R(1)\|A_0\|_j,             \tag{12}
$$
uniformly in $j$. To check this, each of $\mathcal I F$ and the integrals of $W_{i,w}$ in (6) has value bounded by $CR\mathcal M A_0$ and first derivative bounded by $C(A_0+R\mathcal M A_0)$ by (5). Their second derivatives tend uniformly to zero, by the endpoint differentiation formula and $C^2$ regularity. Products of two value errors with up to two derivatives therefore satisfy the bound in (12). For a product of first derivatives use (11) and $2|uv|\le|u|^2+|v|^2$, or the stated first derivative bound for the integral factors and uniform smallness. Bounded $C^2$ coefficients preserve the estimate. This handles all terms in (6), (8), including $\mathcal I N$ by differentiating at the endpoint and using the bounds for $N,N'$ and its integral. No derivative of a weight occurs.

Using (9), (12), $L=0$ and the integral bound by $CR\mathcal M F$ yields
$$
                \|\Re(aF)\|_j\le o_R(1)\|F\|_j .                        \tag{13}
$$
Apply the half-disk argument of [the flat-error proof](excluding-agreement-to-every-order.md) to $g(\tau)=aF(Z(\tau))$. For each fixed $j$, $g(\tau)/\tau^j$ extends continuously to the diameter with value zero at zero. Indeed the boundary power bounds pass into the half-disk by the one-sided estimate in [Section 2 of matching orders](matching-orders-at-a-wall.md), applied with power $j+1$. Integrating the square around the half-disk and taking real parts gives
$$
       \|g\|_j^2\le2\|\Re g\|_j^2+\pi R^{1-2j}
                          \sup_{|\tau|=R,\ \Im\tau\ge0}|g(\tau)|^2 .
$$
Take $R$ small enough that (13) controls the first term by half the left side. Multiply by $r_0^{2j}$ for each $0<r_0<R$ and let $j\to\infty$. Hence $F$ vanishes on the diameter, as does $\rho$. This contradicts nonanalyticity at zero.

It follows that $U_a=1$ at every point of $\Sigma'$ on the interval, since the case $U(0)\ne1$ is excluded. At any point of $\Sigma''$, the expansions constructed there and the sequence of points of $\Sigma'$ force $U\equiv1$ as a series, also excluded. This proves the local claim. In particular the nonanalytic points in such an interval are countable, by taking the isolated points of $\Sigma$ and of $\Sigma'$ separately.

## 6. Passing to a wall arc of uniform length

We explain the exceptional sets when the graph is obtained by finite projection. Take the situation of Section 1 of the [distribution theorem](distributed-nonanalytic-points.md). On a one-sided wall patch the first complex total field, on a fixed determination, has no zeros on the circle of a closed disk $Q$ in the free coordinate. Over the open patch there is a component of its zero set inside $Q$ projecting onto the patch, with both quadratures vanishing on that component. Denote the base wall interval by $I$. Every point of $I$ is reached with the other coordinate free, so $I\subset\overline A$ by [the finite wall result](../scratchpad2/finite-wall-free-characteristic.md).

On any smaller $C^{2,\alpha}$ interval the following argument gives the other part of (1).

* The monic polynomial of the zeros inside $Q$, with multiplicities, has bounded holomorphic coefficients continuous to the edge, by contour integration of the power sums. Its discriminant is not identically zero. Otherwise on an interior disk of constant maximal number of distinct roots, isolating circles give a holomorphic multiple root graph. It cannot be constant, since the complex incident exponential dominates the continued layer on a first-coordinate growth ray with second coordinate fixed, as in the [wall result](../scratchpad2/finite-wall-free-characteristic.md) with coordinates interchanged. A nonconstant multiple graph gives zero value and zero first derivatives on a noncharacteristic subarc, impossible by uniqueness of the analytic Cauchy problem. In fact one may expand in powers of $w-B_a(z)$ there, with coefficient of the second transverse derivative $-B_a'(z)\ne0$.
* The boundary zeros of a nontrivial bounded holomorphic function on the patch, continuous to the edge, have length zero. This follows by conformal flattening and Jensen's formula on a disk with that edge arc, or the bounded holomorphic boundary uniqueness theorem. Thus except on a null set we can isolate all the roots and use simple graphs on smaller patches. At least one such graph carries the joint identities, by projection and the identity theorem. We use countably many smaller patches.
* On such a graph $R^a\ne0$. The boundary zeros of $B_a'$ are null by the same argument. Also $\det(R^a,(R^a)')$ is a bounded holomorphic function on smaller patches and cannot vanish identically. Otherwise a constant nonzero row combination would have both zero value and zero $w$ derivative on the whole graph. The preceding transverse argument would force that row to vanish identically. The two quadratures are independent by their incident parts at infinity. Physical zeros of $q^a$ are isolated by the finite-order expansion in [Section 2 of matching orders](matching-orders-at-a-wall.md) applied to one real row.

The remaining points are covered by countably many intervals satisfying (2). The local claim proves $|I\setminus(A\cup T)|=0$ by a countable cover of $I\setminus T$ by $C^{2,\alpha}$ patches.

Finally, if the theorem failed, take the sequence of matches in the proof of the distribution theorem with every arc satisfying (1) shorter than $1/n$. Its Section 1 shows that a bounded continuation reaching one wall with the other coordinate a fixed distance inside the fluid would produce exactly the projected patch just considered, with base length bounded below independently of $n$. The argument above contradicts the choice of the sequence. This gives the same exclusion for each fixed cutoff and clearance as in that proof. The Green function and limiting obstacle arguments in its Section 2 then apply unchanged. In the case of a competitor contained in the true obstacle, the whole analytic component obtained there also satisfies (1). This proves the theorem.

**What worked.** Taking the difference of two traces before dividing by any vanishing normal derivative gives a kernel with an endpoint zero and a nonzero first derivative. The cancellation in (7) permits repeated improvement of the approximation order. The maximal average in (11) controls the last nonlinear errors without any third derivative.

**Where this stops.** The proof needs a positive local Hölder exponent to gain powers in Section 3. It places no additional length restriction on $T\cap\overline A$. It gives an existential threshold and does not exclude long analytic arcs or decide arbitrary two-wave comparisons.

[Checks](check_holder_walls.py) test the cancellations, the exponent gains and the derivative estimate on polynomial examples. They are independent of the analytic proof.
