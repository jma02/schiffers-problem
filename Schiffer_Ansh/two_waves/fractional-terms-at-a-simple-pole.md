# Fractional terms at a meeting with leading growth of a simple pole

This note treats a branched case where going once around infinity in the second coordinate need not bring the first coordinate back to its original zero curve. It applies locally. An entire closed analytic wall is unnecessary.

Use the hypotheses on the two physical arcs and the access in [the local two-wave test](two-local-arcs-and-two-waves.md), Section 1, with
$$
           0<\lambda=q_o'(v_*)/q_i'(v_*)<1 .
$$
In place of the meromorphic endpoint assumption on $Y$ take the following. In the regular parameter $t=q_i(v)-a$, $a=x_*$, we have a convergent expansion
$$
       Y(t)=\frac B t\left(1+\sum_{l\ge1} b_l t^{l/d}\right),
       \qquad B\ne0,\quad d\ge2,\qquad
       \alpha=\min\{l/d:b_l\ne0,\ d\nmid l\}.                       \tag{1}
$$
Here $d$ is a positive integer, and we assume the minimum exists. Both first-coordinate zeros $a+t$ and $a+t h(t)$ are still holomorphic in $t$, with $h(0)=\lambda$. The same hypotheses are available in the [eccentric circle geometry](two-waves-and-eccentric-circles.md) when the continuation of $F$ to $v_*$ has the expansion (1) in a regular parameter, after conjugating and changing parameter. The first nonintegral exponent relative to the pole is unchanged by a regular analytic change of parameter.

**Theorem.** For any finite nonempty list of incident directions at one positive frequency, let $s$ count distinct directions in the list together with their negatives. If all the full complex sound-soft patterns agree between the obstacles, then
$$
                 s\le \frac{l(l+1)}2,\qquad
                 l=\max(0,\lfloor\alpha\rfloor-2).                   \tag{2}
$$
In particular, one prescribed wave suffices for $\alpha<4$, and any two prescribed nonopposite directions suffice for $\alpha<5$. Opposite directions are included in the one-wave range. The proof does not assume a common-zero theorem for Bessel functions of different fractional orders.

## 1. A monotonicity test for two Bessel orders

In this section $Y_\nu$ denotes the Bessel function of the second kind. Put
$$
 C_{\mu,\nu}(x)=J_\mu(x)Y_\nu(x)-Y_\mu(x)J_\nu(x),\qquad
       D_{\alpha,b}(x)=x^\alpha C_{(b-\alpha)/2,(b+\alpha)/2}(x),
                \quad x>0 .
$$
For any nonintegral $\alpha>0$ and fixed $0<x_0<x_1$ there are at most
$$
                         \max(0,\lfloor\alpha\rfloor-2)              \tag{3}
$$
real values of $b$ for which $D_{\alpha,b}(x_0)=D_{\alpha,b}(x_1)$.

To prove this we derive, for integers $m\ge0$ and $0<\alpha<m+3$,
$$
 \partial_b^m D_{\alpha,b}'(x)=
  \frac{8 x^\alpha\sin(\pi\alpha)}{\pi^2}
       \int_0^\infty (-u)^m\sinh u\, e^{-bu}
                         K_{\alpha-1}(2x\sinh u)\,du .               \tag{4}
$$
The prime differentiates in $x$. All real $b$ are allowed. The integrand has strict sign up to the factor $(-1)^m$, since the modified Bessel function $K_\nu$ is positive for real order and positive argument. For nonintegral $\alpha$ take $m$ equal to (3) and integrate (4) in $x$ from $x_0$ to $x_1$. The $m$-th derivative in $b$ of the difference is strictly signed. For $m=0$ this excludes equality, and otherwise Rolle's theorem proves (3).

Here are details of (4). For real orders with $|\delta|<1$, $\delta=\nu-\mu$, we first have
$$
 C_{\mu,\nu}(x)=-\frac{4\sin(\pi\delta)}{\pi^2}
           \int_0^\infty e^{-(\mu+\nu)u}K_\delta(2x\sinh u)\,du .    \tag{5}
$$
Use the [integral for $K$](https://dlmf.nist.gov/10.32.E9) in the equivalent form $2K_\gamma(z)=\int_{\mathbb R}\exp(-z\cosh t+\gamma t)\,dt$ for $\Re z>0$. In the product $K_\mu(\epsilon-ix)K_\nu(\epsilon+ix)$ put the two integration variables equal to $u+v,u-v$. The exponent becomes
$$
   (\mu+\nu)u-\delta v-2\epsilon\cosh u\cosh v
                                  +2ix\sinh u\sinh v .
$$
For each $u$, shift $v$ by $i\theta$, $\theta=\arctan(x\tanh u/\epsilon)$. The vertical sides at infinity contribute zero by exponential decay, since the real part of the last two terms on the shifted lines from $0$ to $\theta$ is negative with magnitude at least a positive constant times $\cosh(\Re v)$ for fixed $u,\epsilon$. The $v$ integral and Jacobian give the product as
$$
 \int_{\mathbb R} e^{(\mu+\nu)u-i\delta\theta}
 K_\delta\left(2\sqrt{\epsilon^2\cosh^2 u+x^2\sinh^2u}\right)\,du .
$$
Let $\epsilon\downarrow0$. Domination follows from the positive integral by replacing the argument by $2x|\sinh u|$. This is integrable with the exponential weight since $|\delta|<1$. In fact at zero $K_\delta(t)=O(t^{-c})$ for any $c>|\delta|$, and at infinity it decays exponentially, directly by the integral. By the [Hankel connection formulas](https://dlmf.nist.gov/10.27.E8), multiplying the limit by $4 e^{i\pi\delta/2}/\pi^2$ gives $H_\mu^{(1)}(x)H_\nu^{(2)}(x)$. The positive $u$ part is then real and the negative part has phase $e^{i\pi\delta}$. Taking the negative imaginary part proves (5).

Now set $\mu=(b-\alpha)/2,\ \nu=(b+\alpha)/2$. The [derivative recurrences](https://dlmf.nist.gov/10.6.E2) give
$$
                x^{-\alpha}D_{\alpha,b}'(x)
                           = C_{\mu,\nu-1}(x)-C_{\mu+1,\nu}(x).
$$
For $0<\alpha<2$ substitute (5) and differentiate $m$ times in $b$ to obtain (4). For fixed $b,x$ both sides are holomorphic in $\alpha$ on $0<\Re\alpha<m+3$. For the right side use the integral representation to dominate $K_{\alpha-1}$ on each compact set by real order slightly exceeding $|\Re(\alpha-1)|$, locally. The factor $u^m\sinh u$ gives integrability at zero. On the left the Bessel functions are entire in order for fixed positive argument, with removable values at integer orders in the formula for $Y_\nu$. The identity theorem proves (4) throughout the stated range. In particular (4) continues a **difference** of products even where (5) separately no longer converges.

## 2. Returning solutions at the meeting

Suppose the patterns agree. As in Sections 2 and 3 of [the local proof](two-local-arcs-and-two-waves.md), use independent coordinates $X,Y$, put $p=k^2/4$, and continue the measured fields and their physical conjugates. On a fixed disk about $a$ in the first coordinate, with the punctured $t$-disk lifted in the second, we have
$$
       U_{Xt}=-pY'(t)U,\qquad
       U(a+t,t)=U(a+t h(t),t)=0.                                    \tag{6}
$$
One uses the same access path for both zeros. The continuation proof there works unchanged up to any nonzero point of the lifted disk. In particular its differential equation for $U_X$ uses a bounded primitive from the first zero on each compact path.

Let $M$ be continuation by **$d$ full turns** in $t$. This returns the coefficient in (6) to its starting value. Take the complex span $\mathcal V$ of the indicated solutions and all their images under integer powers of $M$. Then
$$
                       \dim\mathcal V<\infty,\qquad
                       \dim\ker(M-I)\ge s.                          \tag{7}
$$
We give the relevant modifications to the meromorphic case. In the angular argument of Section 3 of the local proof, put
$$
    G(z,t)=U(a+t z,t)-U(a,t),\qquad
    tG_t=zG_z-p t^2Y'(t)\int_0^z(G(w,t)-G(h(t),t))\,dw .
$$
On one fixed small circle in $t$ the coefficient $t^2Y'(t)$ is bounded and continuous on the lift. For finite dimensionality only a **single** turn of this differential equation is needed. The homogeneous rotations give the function $\sum_{j\ge1}c_j e^{ij\theta}$ at $z=1$ from the initial Taylor coefficients $c_j$ of $G$. This is an isometry from $\ell^2$ into normalized angular $L^2$. The integral correction is compact there by the factor $1/j$ from the primitive, and evaluation at $h(t)$ is compact since $|h(t)|$ stays below a fixed number less than one. More precisely, after variation of constants the functionals on the initial coefficients for these two terms are norm-continuous in the angle, by uniform square-summability of their tails before the bounded angular evolution and strong continuity of its adjoint. Thus the equality of the two evaluations makes the isometry compact on the initial data space. All the members of $\mathcal V$ obey this same first-turn equation since $M$ uses $d$ turns.

For the rank assertion use the increment computation of [the simple-pole proof](one-wave-at-a-simple-pole.md), Section 1. Each member of $(M-I)\mathcal V$ has horizontal trace entire in $X$ of growth at most $C\exp(C\sqrt{1+|X|})$ on return to the original exterior chart. The computation of that increment uses only $Y_{\rm end}=Y_{\rm start}$, valid for our $d$ turns. The $s$ signed incident directions give independent horizontal plane exponentials modulo this class, by choosing their respective maximizing rays. The physical Green terms have the smaller growth on those rays. Hence the quotient by $(M-I)\mathcal V$ has dimension at least $s$, which gives (7).

Set $w=B/Y(t)$. In the coordinate $t^{1/d}$, $w^{1/d}$ is regular with derivative one when the root is chosen tangent to the identity. The inverse is a convergent series and
$$
 \xi_1(w)=\frac{t}{w},\qquad
 \xi_2(w)=\frac{t h(t)}w
$$
have respective constant coefficients $\rho_1=1,\rho_2=\lambda$. Their terms of nonintegral order below $\alpha$ vanish, and their coefficients at $w^\alpha$ are $c\rho_1,c\rho_2$ for the same $c\ne0$. Indeed $t/w=1+\sum b_l t^{l/d}$, and $t$ itself first has a nonintegral power at $1+\alpha$, so composing the analytic factor $h$ introduces no other term there.

For any nonzero invariant solution put $X=a+w\xi$ and expand
$$
         U(a+w\xi,t(w))=w^{-j}\sum_{u\in d^{-1}\mathbb Z_{\ge0}}
                               w^u L_{j-u}(\xi),\qquad L_j\ne0.     \tag{8}
$$
Here $j\in d^{-1}\mathbb Z$. Indeed invariance makes this single-valued in $w^{1/d}$. The polynomial growth at bounded scaled $X$ follows as in Section 4 of the local proof. On a ray toward zero the diagonal evolution of the positive powers of $G$ is contractive in time $-\log|t|$, and $t^2Y'(t)$ remains bounded by (1). The primitive term is bounded on the coefficient space on any fixed larger scaled disk, and the constant term is recovered from the zero at $h(t)$. Gronwall's inequality is uniform over $d$ lifted turns with the initial circle fixed. Since $w/t\to1$, this gives the Laurent expansion (8) uniformly on compact $\xi$-disks, including derivatives.

The exact equation in $X,w$ is $U_{Xw}=pB w^{-2}U$. Thus each profile in (8) solves its own homogeneous equation.
$$
        \xi L_\gamma''+(\gamma+1)L_\gamma'+pB L_\gamma=0
                         \qquad(\gamma=j-u).                        \tag{9}
$$
The analytic solution at $\xi=0$ is unique up to scale by the Taylor recurrence $l(l+\gamma)a_l=-pB a_{l-1}$. When $\gamma$ is a negative integer its first power is $-\gamma$. All nonzero solutions are proportional on the positive axis to
$$
                    \xi^{-\gamma/2}J_\gamma(k\sqrt{B\xi}),
$$
also for negative integers by $J_{-n}=(-1)^nJ_n$. These statements follow directly from the [Bessel series](https://dlmf.nist.gov/10.2.E2). In particular independent invariant solutions can be chosen with distinct leading $j$ by cancellation of equal leading terms. The dimension is finite and each leading coefficient space has dimension one.

The leading profile vanishes at both $\lambda$ and 1. Multiplication of (9) by $\xi^j\overline{L_j}$ and integration by parts gives
$$
            p B \int_\lambda^1 \xi^j |L_j|^2\,d\xi
                       =\int_\lambda^1 \xi^{j+1}|L_j'|^2\,d\xi>0 .
$$
In particular $B>0$, even though no sign or reality was assumed. Put $x_0=k\sqrt{B\lambda}$ and $x_1=k\sqrt B$. They are fixed across all solutions. We have $J_j(x_0)=J_j(x_1)=0$.

## 3. Counting the leading orders

Fix one leading order $j$. For some positive $\beta$ in the finite list
$$
               \alpha,\quad\alpha-1,\quad\ldots,\quad
                              \alpha-\lfloor\alpha\rfloor
$$
we claim that
$$
                       D_{\beta,2j-\beta}(x_0)
                              =D_{\beta,2j-\beta}(x_1).              \tag{10}
$$

First suppose some coefficient in (8) with $u<\alpha$ from this list is nonzero. Take the **smallest** such $u=\beta$. Substituting $\xi=\xi_i(w)$ into (8), the coefficient at offset $\beta$ is just $L_{j-\beta}(\rho_i)$. Indeed the endpoints have only integral shifts below $\alpha$, so any other contribution would require a smaller offset from the same list. Thus $J_{j-\beta}$ also vanishes at both $x_0,x_1$, giving (10) with both sides zero.

Otherwise take $\beta=\alpha$. The equations at this offset now read
$$
                    L_{j-\alpha}(\rho_i)+c\rho_i L'_j(\rho_i)=0,
                           \qquad i=1,2.                            \tag{11}
$$
The earlier coefficients in the same fractional class vanish, and only the leading term can use the new displacement $c\rho_i$. The second term is nonzero since the two zeros of $L_j$ are simple by ordinary differential equation uniqueness. Substitution of the profiles into (11) gives equality at $x=x_0,x_1$ of the ratios
$$
                         \frac{x^\alpha J_{j-\alpha}(x)}
                                      {x J_j'(x)}.
$$
At these zeros $-J_j'(x)Y_j(x)=2/(\pi x)$ by the [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2). This proves (10) also in the second case.

For fixed $\beta$, distinct $j$ give distinct $2j-\beta$. By (3) there are at most $\max(0,\lfloor\beta\rfloor-2)$ such $j$. Summing this bound over the list gives $l(l+1)/2$. By (7) at least $s$ distinct leading orders are necessary. This proves (2). $\square$

**Check.** The [numerical comparison](check_fractional_cross_product.py) evaluates (4) against the recurrence for the cross product at five half-integral gaps from $1/2$ through $9/2$, including negative orders and the first two derivatives in $b$. The largest normalized difference was below $10^{-18}$ at 34 decimal digits. The strict sign and the counting argument use the integral, independently of quadrature.

**What worked and what remains.** The coordinate $w=B/Y$ moves all fractional corrections out of the equation and into its two zero locations. A smaller offset in the same fractional class can intervene, which is why the sum over the list in Section 3 is necessary. For large $\alpha$ the bound in (2) can allow every required direction. We have not established the meeting or the assumed expansions for general obstacles.
