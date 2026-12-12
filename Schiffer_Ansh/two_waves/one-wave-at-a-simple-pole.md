# One wave suffices at the simple pole for eccentric circles

Let $F$ be holomorphic, regular and injective on a neighborhood of the closed unit exterior, with a simple pole at infinity. In the plane let $K,W$ be the Jordan domains bounded by
$$
               F(\{|w|=1\}),\qquad F(\{|w-c|=R\}),
                        \quad c>0,\quad R>1+c .
$$
Put $b=R^2-1-c^2$ and $v_*=-2c/(b+\sqrt{b^2-4c^2})\in(-1,0)$.

**Theorem.** Suppose $F$ continues from the inner side of $-1$ along a path in the punctured unit disk avoiding the positive real axis to a meromorphic germ at $v_*$. Then for each $k>0$ and each $d\in S^1$ the full complex sound-soft patterns satisfy
$$
                        u_K^\infty(\cdot,d)\ne u_W^\infty(\cdot,d).
$$
The [eccentric-circle proof](two-waves-and-eccentric-circles.md) establishes this for a regular germ or a pole of order greater than one. Its simple-pole argument required two waves. We settle the simple pole here, including the case when the two Bessel zeros in that argument are present.

We first construct a solution that returns unchanged after one turn at the pole but retains the change of the measured field on an independent circuit around the obstacle. These two different circuits are essential. The first property allows the solution to extend to the entire plane in one coordinate. The second is incompatible with its zeros on the closed outer wall.

## 1. Continuation and a conserved integral

Suppose equality holds for one plane. Use $X=x_1+i x_2$, $Y=x_1-i x_2$ and $p=k^2/4$. Write $U$ for the total field of $K$ and include the separate solution obtained by complexifying its physical conjugate. Both solve $U_{XY}=-pU$ and vanish on the two walls, by Rellich's lemma. Write $F^\#(v)=\overline{F(\bar v)}$.

We recall the continuation from [Section 1 of the eccentric-circle proof](two-waves-and-eccentric-circles.md). With $Y=F^\#(v)$ the two first coordinates at zeros are
$$
                  q_1(v)=F(1/v),\qquad q_2(v)=F(c+R^2/(v-c)).
$$
The second identity starts on the physical outer arc about $v=c-R$, and the first at $v=-1$. From $-1$ use the conjugate of the given access path. Both tracks stay on the cover of the exterior of $K$ after that crossing. They reach the same lift of $a=F(1/v_*)$ since the slit disk is simply connected and the lifts agree at the meeting on the negative real access. In particular $a$ is in the physical exterior of $K$.

Take $t=q_1(v)-a$ as local parameter. This is a regular parameter, and the simple-pole case gives
$$
 \begin{gathered}
           Y(t)=B/t+O(1),\qquad B\ne0,\qquad
           q_1=a+t,\quad q_2=a+t h(t),\\
           h(0)=\lambda=R^2v_*^2/(v_*-c)^2\in(0,1).
 \end{gathered}
$$
Use $U(X,t)$ for the pulled-back solution locally. On a fixed disk about $a$ and the logarithmic cover of a punctured $t$-disk we have
$$
      U_{Xt}=-pY'(t)U,\qquad U(q_1(t),t)=U(q_2(t),t)=0 .             \tag{1}
$$
Both identities persist on every turn. Continuation along the access and its reverse is available on compact parts of the lifted $X$ exterior by integrating the equation for $U_X$ with the primitive based at a known zero. The local analytic rim germ handles $v=-1$. Along the initial segment the outer zero supplies the primitive. The same conclusions hold for the complexified conjugate.

Let $\mathcal V$ be the complex span of these two solutions and their continuations through any integer number of turns about $t=0$, and $M$ the operator of one such positive turn. We use three facts about (1) proved in [Sections 3 and 4 of the local calculation](two-local-arcs-and-two-waves.md). They require only the local simple pole, the fixed disk and $|h(0)|<1$.

1. $\mathcal V$ is finite dimensional. In the scaled variable $\xi=(X-a)/t$ the trace on $\xi=1$ over one turn is the rotating Taylor series plus a compact operator on its square-summable coefficients. Evaluation at $h(t)$ is compact, so equality of the traces makes the isometric Fourier map compact on this solution space.
2. For $H\in\ker(M-I)$, $H\ne0$, the scaled expression has a leading term
$$
             H(a+t\xi,t)=t^{-j}(L_j(\xi)+O(t)),\qquad j\in\mathbb Z,
$$
locally uniformly in $\xi$, including derivatives. The polynomial growth in $1/|t|$ used here follows from the bounded integral term and the contracting diagonal evolution on a ray. Equation (1) gives
$$
        \xi L_j''+(j+1)L_j'+pB L_j=0,\qquad L_j(1)=L_j(\lambda)=0 .
$$
The coefficient recurrence gives, up to a constant,
$$
                 L_j(\xi)=\xi^{-j/2}J_{|j|}(k\sqrt{B\xi}).
$$
3. In particular $\dim\ker(M-I)\le2$. The leading profile is unique up to scale for each $j$. By [Siegel's theorem on common Bessel zeros](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/ezeros.pdf#page=2) the nonzero root at $k\sqrt B$ determines $|j|$. Cancellation of the leading coefficient proves the dimension bound.

We spell out why both dimensions are required here. Every member of $(M-I)\mathcal V$, at a fixed starting $t$ in the punctured disk, is entire in $X$ with bound $C\exp(C\sqrt{1+|X|})$. In fact for a solution $H$ integrate
$$
            H_t(X,t)=-pY'(t)\int_a^X H(S,t)\,dS+H_t(a,t).
$$
The constant-base primitive commutes with itself along the circuit and $Y$ returns to its starting value. The contribution from the initial data is therefore unchanged. The increment is the integral of $H_t(a,t)$ times
$$
           \sum_{l\ge0}\frac{[-p(Y_{\rm end}-Y(t))(X-a)]^l}{(l!)^2}.
$$
Transport back along any compact access preserves this entire-function bound. Indeed use the same constant-base formula with the continued scalar derivative at $a$ as forcing. On the initial entire input the $l$-fold primitive costs at most $|X-a|^l/l!$ times the maximum along the straight segment. The other factorial comes from exponentiation. This reasoning only requires the germs at $a$ on the lifted path.

Return to the physical outer arc. At fixed $Y$ there, the two original horizontal traces are independent modulo this growth class. Their incident terms have distinct exponents $ik\bar d X/2$ and $-ik\bar d X/2$, writing $d$ as a complex unit number. The scattered terms have at most the displayed square-root exponential growth on a fixed large turn by the continued Green formula, since the other coordinate is fixed in the exterior. Continue any alleged identity along exterior paths to the two rays maximizing the two respective exponentials. The growing coefficient must vanish on each ray. Hence
$$
              \dim\mathcal V/(M-I)\mathcal V
              =\dim\ker(M-I)=2 .                                   \tag{2}
$$

The new step is to show that each class in this quotient has a representative fixed by $M$. For $H,G\in\mathcal V$ consider the alternating bilinear form
$$
           \mathcal W(H,G)=\int_{q_2(t)}^{q_1(t)}
                                     (H_XG-HG_X)\,dX .              \tag{3}
$$
It is constant in $t$. The endpoint terms vanish and after differentiation the two terms with mixed derivatives cancel by (1). Integrating the remaining $H_X G_t-H_t G_X$ by parts gives zero, again by (1) and the zero endpoints. Thus $\mathcal W(MH,MG)=\mathcal W(H,G)$.

By (2) there are invariant solutions with the two leading exponents $j=n,-n$ for an integer $n>0$. Normalize both leading profiles as above. We have $B>0$. Indeed $f(r)=J_n(k\sqrt B\,r)$ vanishes at 1 and is regular at zero. Integrating the radial Bessel equation against $r\bar f$ gives
$$
 k^2 B\int_0^1 r|f|^2\,dr
                  =\int_0^1 (r|f'|^2+n^2|f|^2/r)\,dr>0 .
$$
Use $\xi=(X-a)/t$ in (3) and let $t\to0$ on a ray. The opposite powers of $t$ cancel. With $L_n$ first the resulting integral is
$$
       \int_\lambda^1 (L_n' L_{-n}-L_n L_{-n}')\,d\xi
                  =-n\int_\lambda^1 J_n(k\sqrt{B\xi})^2
                                    \frac{d\xi}{\xi}\ne0.           \tag{4}
$$
Thus (3) is nondegenerate on $\ker(M-I)$. For fixed $H$ in that kernel, $\mathcal W(H,(M-I)G)=0$ for every $G$. The kernel and image of $M-I$ therefore have zero intersection, and by dimension they are complementary. In particular we can write the physical solution as
$$
                        U=H+J,\qquad MH=H,\qquad
                        J\in(M-I)\mathcal V .                        \tag{5}
$$
The difference $J$ in (5) is entire in $X$ on return to the physical arc. Both $H$ and $J$ still satisfy the two zero identities since they belong to $\mathcal V$.

## 2. The independent circuit around the physical wall

Near $X=a$, $H$ in (5) is single-valued on the punctured $t$-disk. Since $Y$ has a simple pole, $t$ is a single-valued holomorphic function of $1/Y$ near zero. Thus $H$ is a solution of $H_{XY}=-pH$ in the product of a disk in $X$ with the exterior of a large disk in $Y$. Write its Laurent series there as $\sum_{l\in\mathbb Z} A_l(X)Y^l$. The recurrence
$$
                           (l+1) A_{l+1}'=-p A_l
$$
at $l=-1$ forces $A_{-1}=0$ and then every negative coefficient is zero. The remaining power series converges locally normally for all finite $Y$ by Cauchy estimates on arbitrarily large circles. **Thus $H$ is entire in $Y$ near $X=a$.** This statement uses single-valuedness on the full product, which is why the simple pole matters.

Fix the initial physical value $Y_0=F^\#(c-R)$. Transport back along the same lifted path used above. Near $a$ the entire function of $Y$ just constructed gives exactly the continued $H$ by substitution along that path and uniqueness of analytic continuation. Its horizontal data at $Y_0$ equal $U(X,Y_0)-J(X,Y_0)$, with $J$ entire in $X$. Consequently $H$ continues in $X$ along every exterior path on the cover of $\mathbb C\setminus\overline K$, **remaining entire in $Y$**. Indeed use the horizontal data just obtained, the entire vertical data at $a$, and the identity
$$
 H(X,Y)=H(X,Y_0)+H(a,Y)-H(a,Y_0)
                       -p\int_a^X\int_{Y_0}^Y H(S,T)\,dT\,dS .
$$
The iterates on each compact path and finite $Y$-disk converge by the two ordered factorials. Start at the lift of $a$ used in the return and follow the original horizontal paths in reverse to reach the physical outer arc. This recovers the same germ as (5) there. On a neighborhood of that arc $U-H$ is entire in $X$ for every nearby $Y$ by the same return calculation or the rectangle identity starting with $J$.

The second zero identity for $H$ gives $H(X,\bar X)=0$ on the starting arc of $\partial W$. The entire closed curve is real analytic and in the exterior of $K$. Continuing this identity along it, the zero persists throughout a full positive turn. At the end, $Y$ has returned to the initial value with no change in the function from this variable, since $H$ is entire in $Y$ on each lifted $X$ chart. Write $\Delta_X$ for the change on a positive circuit in $X$ alone around $K$. We have proved
$$
           (\Delta_X H)(X,\bar X)=0
                      \quad\text{on the starting outer arc}.         \tag{6}
$$
For $Y$ near $Y_0$, $\Delta_X H=\Delta_X U$ since $U-H$ is entire in $X$ there.

We compute this last change using the physical layer, including why it cannot vanish on the wall. Use the outgoing fundamental solution $\Phi=(i/4)H_0^{(1)}(k|x-y|)$. The scattered field of each solid $D=K,W$ has the representation
$$
                \int_{\partial D}\Phi(x-y)\sigma_D(y)\,ds_y,
$$
with $\sigma_D$ the negative exterior normal derivative of its total field, for the normal pointing out of the solid. This follows by extending the total field by zero and subtracting the incident wave. Rellich equality, or simply equality of the far fields of these layers, gives
$$
           \int_{\partial K}e^{-ik\theta\cdot y}\sigma_K(y)\,ds_y
          =\int_{\partial W}e^{-ik\theta\cdot y}\sigma_W(y)\,ds_y
          =:f(\theta)\qquad(\theta\in S^1).
$$
In the kernel the logarithmic term is
$-(4\pi)^{-1}J_0(k\sqrt Q)\log Q$ with $Q=(X-y)(Y-\bar y)$ in complex notation. The rest is entire in $Q$, as in the [Green jump computation](two-zeros-at-an-essential-end.md), Section 1. On the $X$ circuit every source on $\partial K$ has winding one. The incident plane is single-valued. It follows on the real slice that
$$
  \begin{aligned}
  (\Delta_X U)(X,\bar X)
        &=-\frac i2\int_{\partial K} J_0(k|x-y|)\sigma_K(y)\,ds_y\\
        &=-\frac{i}{4\pi}\int_{S^1} e^{ik\theta\cdot x} f(\theta)\,ds_\theta .
  \end{aligned}                                                     \tag{7}
$$
The second equality uses the circular average formula for $J_0$. This is a regular real analytic function on the whole plane. By (6) it vanishes on an arc of $\partial W$, hence on all of $\partial W$. Multiply (7) by $\overline{\sigma_W(x)}$ and integrate there. The result is
$$
                  0=-\frac{i}{4\pi}\int_{S^1}|f(\theta)|^2\,ds_\theta .
$$
This would make the physical scattered field zero by Rellich's lemma, contradicting the nonvanishing incident trace. This proves the theorem. $\square$

**Scope of the circuit argument.** The simple-pole proof also works without the eccentric-circle formulas if the two continuations in (1) have the indicated access and return on one lift, with $0<\lambda<1$, and the second zero comes from a real analytic closed outer wall in the inner exterior enclosing the whole inner obstacle. The exterior access must allow the fixed first coordinate $a$ and a return to the physical arc as above. Only an open arc would not by itself supply (6). The argument does not establish such a meeting for general obstacles, and a pole with fractional lower powers need not have a single-valued inverse in $1/Y$.

**Check.** The [Bessel check](check_pole_pairing.py) deliberately sets the two endpoints at distinct zeros of the same Bessel function. It compares the differentiated profiles in (4) with the reduced integral and verifies the sign. No numerical exclusion of common zeros is used.
