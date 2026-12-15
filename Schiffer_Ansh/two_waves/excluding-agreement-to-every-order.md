# The derivative ratios cannot agree to every order at a smooth nonanalytic wall

Let $E$ be the connected exterior of a bounded nonempty planar sound-soft obstacle with $C^2$ boundary. Fix $k>0$ and two distinct incident plane wave directions, possibly opposite. Use $z=x_1+i x_2$ and $w=x_1-i x_2$ for the independent coordinates of the continued real and imaginary parts $V$ of the two total fields. Then $V_{zw}=-pV$, $p=k^2/4$.

Suppose a joint zero curve approaches $(0,b)$ on one determination, $0$ on a smooth wall patch with horizontal tangent and fluid above, $b$ in the conjugate exterior. Suppose the wall is **not real analytic at zero**. The [one-branch theorem](one-branch-at-a-smooth-wall.md) gives exactly one arriving graph $w=B_a(z)=b+\lambda z^N+O(z^{N+1})$ with integer $N\ge1$ and $\lambda\ne0$. For a basis of four rows with distinct physical orders $h_i$, let $m_i$ denote the orders at $b$ of $V_i(0,w)$. Define on the physical edge
$$
        e=Nm_i-h_i,\qquad
        K_i(z)=z^{-e}\frac{V_{i,z}(z,B_a(z))}{V_{i,z}(z,\bar z)} .
$$
The exponent $e$ and the nonzero constant term of $K_i$ are independent of $i$.

**Theorem.** The four Taylor series of $K_i$ cannot all coincide. Consequently, the first degree at which the four coefficients differ **exists** and is odd, $2s+1$ with $s\ge1$. All the restrictions in (2) of [the first-difference theorem](first-difference-at-a-smooth-wall.md) apply, including the square identity on the next group of coefficients. There is no alternative of infinite order agreement.

The proof below uses only two real rows once the Taylor series of the wall, graph and fields are known to converge. Three real rows were needed in the [convergence proof](convergence-when-all-derivative-ratios-agree.md). These results apply to an exposed arc of a candidate second boundary if continuation reaches the specified pair. They do not imply that every candidate has such an arc and contact.

## 1. The convergent series and the actual solution

Suppose all series agree. By linearity the agreement holds on all rows, so take two real rows of distinct orders $h_1,h_2$. By the convergence proof let $S,B$ be the holomorphic germs given by the Taylor series of the physical value $\bar z$ and the remote value $B_a(z)$, respectively. Use $P_i$ for the analytic field given by the physical Taylor series, and $Y_i$ for the one given by the remote Taylor series. Then
$$
 \begin{aligned}
     P_i(z,S(z))&=Y_i(z,B(z))=0,\qquad
       q_i(z)=P_{i,z}(z,S(z))\sim d_i z^{h_i-1},\\
     Y_{i,z}(z,B(z))&=U(z)q_i(z),\qquad
       U(z)=z^e(k_0+O(z)),\quad k_0\ne0 .                        \tag{1}
 \end{aligned}
$$
All identities of convergent series are identities of germs. The real analytic reference wall is $z=X+i\phi_0(X)$, obtained by inverting $(z+S(z))/2$ near zero. Its coefficients in real $X$ are those of the actual wall. Write
$$
         Q_i(z)=-\tfrac i2(1+1/S'(z))q_i(z).
$$
On the reference wall this is $-1/2$ times the vertical derivative of the real physical slice of $P_i$, by differentiation of the first identity in (1). Thus $Q_i$ is real on that arc, and $q_i/Q_i$ is a common holomorphic unit.

Put $W_i=V_i-Y_i$ near the remote pair and define
$$
 \begin{aligned}
       H_i(z)&=W_i(z,B(z)),\qquad F_i(z)=H_i(z)/Q_i(z),\\
       \Delta(z)&=B_a(z)-B(z),\qquad
       G(z)=\frac{q_i(z)}{Q_i(z)}\,\frac{U(z)}{B'(z)}\,\Delta(z).
 \end{aligned}                                                     \tag{2}
$$
In particular $G$ is the same for both rows. All these functions are holomorphic on the fluid side and flat at the point, meaning $O(|z|^j)$ for every $j$, also with every fixed number of derivatives on the edge. This follows from smoothness and the all-order expansions used in [Section 1 of the coefficient proof](two-more-coefficients-at-a-smooth-wall.md). Division by a fixed finite power preserves flatness.

Since $W_i(0,w)=0$ near $b$, the transfer formula (6) in the convergence proof gives
$$
       W_i(z,w)=H_i(z)+\int_0^z K_B(z,w,u)H_i(u)\,du,\qquad
                       K_B(z,w,z)=p(B(z)-w).                      \tag{3}
$$
Here $K_B$ is analytic in the small first and last arguments and on a disk in $w$ containing the fixed path from the physical lift to $b$. This follows by iteration of (6) there, since $B$ now converges. The formula extends the difference along that path. At the physical end one has
$$
       V_i(z,\bar z)=P_i(z,\bar z)+2\Re W_i(z,\bar z).             \tag{4}
$$
Indeed $V_i(z,0)-P_i(z,0)=W_i(z,0)$ by (3) of the convergence proof, with the same path and axis data used for $Y_i$. At $z=0$ use real symmetry. The sum of $W_i$ and its reflected conjugate has these two axis values, so equality follows by double integration of the mixed equation.

Choose a regular conformal chart $Z$ from an upper half-disk to the actual fluid, smooth to the edge with $Z(0)=0$, $Z'(0)=1$. On its real diameter write $z=Z(x)$, $X=\Re z$, $\rho(x)=\Im z-\phi_0(X)$. In formulas on this diameter we suppress composition with $Z$ in $H_i,F_i,G,\Delta$. Define
$$
 \begin{aligned}
  (\mathcal A_i f)(x)&=\int_0^x
    \frac{Q_i(Z(y))}{Q_i(Z(x))}
        K_B(Z(x),\overline{Z(x)},Z(y)) Z'(y)f(y)\,dy .
 \end{aligned}                                                     \tag{5}
$$
We shall prove that the two trace conditions have the form
$$
          F_i=G+E_i,\qquad
          \rho=\Re(F_i+\mathcal A_i F_i)+J_i,                     \tag{6}
$$
with errors negligible even after two derivatives in the precise sense below.

## 2. A bound on quadratic errors

Set $D=x\,d/dx$ and $\mathcal T f(x)=\int_0^1 f(vx)\,dv$. We use the following elementary estimate. For a smooth flat scalar $f$ on the diameter, for every fixed $L>0$,
$$
     \sum_{j=0}^2 |D^j f(x)|^2\le C_L |x|^L \mathcal T |f|(x).    \tag{7}
$$
To prove it, let $g(v)=f(vx)$ on $[1/2,1]$, $A=\int_0^1 |f(vx)|\,dv$ and $B=\sup_{1/2\le v\le1}|g^{(5)}(v)|$. For $0<l\le1/2$ the Taylor polynomial of order four at $1$ gives
$$
        |g^{(j)}(1)|\le C\left(l^{-j-1} A+l^{5-j} B\right)
                                                \qquad (j\le2).
$$
Indeed after rescaling the last interval of length $l$ to unit length, every coefficient of a polynomial of degree at most four is bounded by a constant times its integral norm, by equivalence of finite-dimensional norms. The integral of the Taylor error costs $C l^6 B$. Take $l=(A/(A+B))^{1/6}/2$ if $A>0$. The square of the right side is at most $C A(A+B)$ for $j\le2$. If $A=0$ the claim is immediate. Both $A$ and $B$ are flat in $x$, and $D^2 f(x)=g''(1)+g'(1)$, which proves (7) on both sides.

For $|x|<R$ write
$$
           \|f\|_m=\left(\int_{-R}^R |x|^{-2m}|f(x)|^2 dx\right)^{1/2},
          \qquad \mathcal N_m=\|G\|_m+\|\rho\|_m+\sum_i\|F_i\|_m .
$$
For $m\ge2$ we have $\|\mathcal T |f|\|_m\le (m+1/2)^{-1}\|f\|_m$ by scaling and the integral triangle inequality. All constants below are uniform in $m$ and small $R$. We claim for every fixed integer $l\ge0$,
$$
          \sum_{j=0}^2\big(\|D^j E_i\|_{m+l}
                          +\|D^j J_i\|_{m+l}\big)\le C_l\mathcal N_m .
                                                                    \tag{8}
$$

Here are details including the derivatives. On the diameter the variables $\Delta,H_i$ are fixed smooth multiples of $G,F_i$ respectively up to finite powers of $x$, by (2). Their first two Euler derivatives obey the corresponding bounds by the product rule. Formula (3) and differentiation at the outer endpoints show that $W_i$ evaluated at $Z(x)$ and any bounded smooth argument $w=w(x)$ in a smaller disk, with up to two Euler derivatives and any fixed number of $w$ derivatives, is bounded by
$$
   C |x|^{-a}\left(\sum_{j=0}^2 |D^j F_i(x)|+\mathcal T |F_i|(x)\right)
$$
for some fixed $a\ge0$. In the integral itself use bounded $Q_i$ and the length bound for $Z$ on the interval. The kernels and their derivatives are bounded. This estimate holds uniformly also for the segments of trial arguments used below. It holds for $W_i/Q_i$ after a possible increase of $a$. The square of any such bound is at most $C_L |x|^L\mathcal T |F_i|(x)$ for every $L$, by (7) and flatness of $\mathcal T |F_i|$. The same reasoning applies to $\Delta$ in terms of $G$ and to the vertical error $\rho$.

For the first equation of (6) use $V_i(z,B+\Delta)=0$, $Y_i(z,B)=0$ and $Y_{i,w}(z,B)=-U q_i/B'$ from (1). Exactly,
$$
 \begin{aligned}
 Q_i E_i={}&-\Delta^2\int_0^1 (1-v)Y_{i,ww}(z,B+v\Delta)\,dv\\
            &-\Delta\int_0^1 W_{i,w}(z,B+v\Delta)\,dv .
 \end{aligned}                                                     \tag{9}
$$
In the second equation of (6) use (4) and the fact that the actual trace is zero. Write $z_0=X+i\phi_0(X)$. Taylor expansion in the vertical argument gives
$$
     0=-2 Q_i(z_0)\rho+\rho^2 L_i(x)
                    +2\Re\big(Q_i(z)(F_i+\mathcal A_i F_i)\big),
$$
with $L_i$ smooth. Divide by the real $2Q_i(z_0)$, nonzero off zero. The difference $Q_i(z)-Q_i(z_0)$ is $\rho$ times a smooth function, and $F_i+\mathcal A_iF_i=W_i(z,\bar z)/Q_i(z)$. Consequently every error in (6), including after two Euler derivatives, is a sum of products of two factors controlled above times smooth coefficients and at worst finite inverse powers of $x$. This includes differentiation of the coefficients, since $Q_i(z_0)$ is a smooth unit times $x^{h_i-1}$. Bounding products by sums of squares proves a pointwise bound for the errors and the indicated derivatives by
$$
       C_L |x|^L \mathcal T\left(|G|+|\rho|+\sum_i |F_i|\right)(x)
$$
for every fixed $L$. Taking $L=l$ gives (8).

The kernel in (5) is uniformly bounded on the integration segment since the quotient of $Q_i$ values is bounded by $C|y/x|^{h_i-1}$. Thus $\|\mathcal A_i F_i\|_m\le C R\|F_i\|_m$. Taking $l=1$ in (8) makes the errors in weight $m$ at most $C R\mathcal N_m$. Using the first equation of (6) and then the second gives, after absorption,
$$
                            \mathcal N_m\le C\|G\|_m .              \tag{10}
$$

## 3. Removal of the linear integral

Subtract the two equations for $\rho$ in (6), substitute the equations for $F_i$, and divide by real $x$ off zero. This gives
$$
       \Re\left(\frac{(\mathcal A_2-\mathcal A_1)G}{x}\right)=E,
                \qquad \sum_{j=0}^2\|D^j E\|_m\le C R\|G\|_m.      \tag{11}
$$
Indeed (8) with $l=2$ controls the errors after division by $x$, using (10). To apply it to $\mathcal A_i E_i/x$, put $y=xv$ in (5). The resulting multiplier of $E_i(vx)$ is smooth on the closed rectangle in $x,v$, since $Q_i(Z(x))=x^{h_i-1}$ times a smooth unit. Differentiate under the integral and apply the norm bound for $\mathcal T$.

With the same substitution the complex expression on the left of (11) is
$$
     p b\int_0^1 (v^{h_2-1}-v^{h_1-1})G(vx)\,dv
                         + x\int_0^1 L(x,v)G(vx)\,dv,             \tag{12}
$$
where $L$ is smooth and $L(x,1)=0$. In fact the constant-in-$x$ kernel follows from $K_B(0,0,0)=pb$ and $Z'(0)=1$. At $v=1$ both quotients of $Q_i$ values equal one, so their difference vanishes identically there. Subtracting the constant kernel and dividing by $x$ preserves this endpoint zero.

Apply the real operator
$$
                \frac{(D+h_1)(D+h_2)}{h_1-h_2}
$$
to (11). The first term of (12) becomes $p b G$, since $(D+h)\int_0^1 v^{h-1}G(vx)\,dv=G(x)$ for $h>0$. For the second term use
$$
         D\int_0^1 L(x,v)G(vx)\,dv
            =L(x,1)G(x)+\int_0^1
                    \big(D L-\partial_v(vL)\big)G(vx)\,dv .
$$
The first endpoint term vanishes. Applying this identity twice introduces at most a bounded multiple of $G(x)$ and an integral with bounded kernel, with no derivative of $G$. The outer factor $x$ remains, so the norm of the result is bounded by $C R\|G\|_m$. We obtain
$$
                         \|\Re(p b G)\|_m\le C R\|G\|_m            \tag{13}
$$
for every integer $m\ge2$ with $C$ independent of $m$.

Finally $p b\ne0$ and $g(\tau)=p b G(Z(\tau))$ is holomorphic on the upper half-disk, continuous up to the edge and flat at zero. Choose $R$ so small that (13) implies $\|\Re g\|_m\le\|g\|_m/2$. Integrate $(g(\tau)/\tau^m)^2$ around the half-disk of radius $R$, by interior approximation. The diameter weight is real before squaring. Thus
$$
         \|g\|_m^2\le 2\|\Re g\|_m^2
              +\pi R^{1-2m}\sup_{|\tau|=R,\ \Im\tau\ge0}|g(\tau)|^2 .
$$
For each $r<R$ multiply the resulting bound by $r^{2m}$ and send $m$ to infinity. The unweighted norm on $(-r,r)$ is zero. Hence $g=0$ by reflection, and (10) gives $\rho=0$. The actual wall coincides with the analytic reference arc. This contradicts the hypothesis and proves the theorem.

**What worked and what remains.** At first order the two normalized field errors in (6) coincide. The difference of their integral kernels vanishes at the upper endpoint, so it can be differentiated twice without a loss on the unknown. Estimate (7) makes the nonlinear terms harmless in norms with arbitrarily large weights. The [exact checks](check_excluding_agreement.py) test these cancellations. The argument rules out agreement to all orders. A finite odd first difference satisfying the additional identities, and comparisons in which this contact does not occur, still need separate arguments.
