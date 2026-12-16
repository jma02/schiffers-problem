# Two tangent zero curves with the other coordinate tending to infinity

We give a one-wave test for two short planar wall arcs. In particular it distinguishes the two obstacles for **every prescribed pair**, including opposite directions. The arcs need not meet in real space. Their complex continuations approach one another, with equal first derivatives in the example below. This is the case where the strict inequality between slopes in [the two-arc argument](two-local-arcs-and-two-waves.md) fails.

Use independent complex variables $X=x_1+ix_2$, $Y=x_1-ix_2$ and put $p=k^2/4$. The Helmholtz equation is $U_{XY}=-pU$. Start with a nonzero holomorphic solution germ. The following statement is local and independent of radiation.

**Theorem 1.** Suppose $t\to0$ along a ray. More generally take $t=e^{-s+i\theta(s)}$, $s\to+\infty$, with $\theta$ continuously differentiable and $\theta'$ bounded. Suppose $Y(t)$ and $h(t)$ are holomorphic along this path, $Y$ nonconstant, and $U$ continues along it on the same determination for the two identities
$$
               U(a+t,Y(t))=U(a+th(t),Y(t))=0 .                     \tag{1}
$$
Assume the field germs are available holomorphically on a neighborhood of the horizontal slices $|X-a|\le R|t|$ for one fixed $R>1$. Then it is impossible that
$$
           0<|h(t)-1|\longrightarrow0,\qquad
             |tY(t)|=o\!\left(\log^2\frac1{|h(t)-1|}\right).        \tag{2}
$$
In particular a bounded product $tY(t)$ suffices. No bound on $Y'(t)$ or the growth of $U$ is needed. The conclusion is unchanged if the second condition is replaced by
$$
   \limsup_{t\to0}\frac{p|tY(t)|}{\log^2(1/|h(t)-1|)}
                                   <\frac1{4(R+1)}.                \tag{3}
$$

## 1. Removing the derivative of the unbounded coordinate

At a current parameter $t$ use a variable $z$ in the disk $|z|<R$ and define
$$
 \begin{aligned}
   F(t,z)&=U_X(a+tz,Y(t)),\qquad D=z\partial_z,\qquad
              (Jf)(z)=\int_1^z f(w)\,dw,\\
   b(t)&=-p\,tY(t),\qquad G(t,\cdot)=e^{-b(t)J}F(t,\cdot).
 \end{aligned}
$$
Use the Hilbert norm $\|f\|^2=\sum_{j\ge0}R^{2j}|f_j|^2$ on power series $f(z)=\sum_{j\ge0}f_j z^j$. The primitive $J$ is bounded since integration from zero is bounded and evaluation at the interior point 1 is continuous. The exponential is the usual norm-convergent operator series. All functions on the slices are holomorphic past the circle and remain so after applying the exponential, by using a slightly larger disk at each parameter. In particular $D$ and its powers can be used on these functions.

The first zero gives $U(a+tz,Y(t))=t JF(t,z)$ and therefore
$$
              tF_t=DF+(tb'-b)JF,\qquad JF(t,h(t))=0.               \tag{4}
$$
A nonzero solution germ cannot have $F(t,\cdot)=0$ at any point of the path. To see this, work locally at fixed $X$ on a slightly smaller neighborhood containing the moving base point $a+t$. There $U_X$ evolves by the bounded equation
$$
       \partial_t U_X(X,Y(t))
               =-pY'(t)\int_{a+t}^X U_X(S,Y(t))\,dS.
$$
Zero initial data give zero solution locally, and the first zero in (1) then gives $U=0$ on an open set since $Y$ is nonconstant.

Integration by parts gives $[D,J]f=Jf+f(1)\mathbf1$. In
$e^{-bJ}D e^{bJ}$ integrate the derivative of $e^{-uJ}D e^{uJ}$ from $0$ to $b$. Since $(e^{uJ}G)(1)=G(1)$, the $bJ$ term cancels the $-bJ$ in (4) and we get
$$
       tG_t=DG+B_b G(t,1),\qquad
       B_b(z)=\int_0^b(e^{-uJ}\mathbf1)(z)\,du
          =\sum_{j\ge0}\frac{(-1)^j b^{j+1}(z-1)^j}{j!(j+1)!}.       \tag{5}
$$
This calculation also follows by absolutely convergent series on slightly smaller disks. It removes $b'$ exactly. The same use of a primitive at a moving zero appears in [the bounded-coordinate argument](two-merging-zero-curves.md).

Write $\epsilon=|h-1|$. By the circle norm or by the series,
$$
      \|B_b\|\le |b|\exp(2\sqrt{(R+1)|b|}).
$$
Here $\sum x^j/(j!)^2\le e^{2\sqrt x}$ for $x\ge0$, by taking diagonal terms in the square of the exponential series. On the segment from 1 to $h$ the values of $G,G_z$ are bounded by $C_R\|G\|$ once $\epsilon$ is small. By (4),
$$
       0=\frac{(Je^{bJ}G)(h)}{h-1}.
$$
The term at order zero in $b$ differs from $G(1)$ by at most $C_R\epsilon\|G\|$. The higher terms have sum of absolute values at most
$$
   C_R\|G\|\sum_{j\ge1}\frac{(|b|\epsilon)^j}{j!(j+1)!}
         \le C_R\|G\||b|\epsilon\exp(2\sqrt{|b|\epsilon}).
$$
Thus under (3) both
$$
         \frac{|G(t,1)|}{\|G(t)\|}\to0,\qquad
         \frac{\|B_b G(t,1)\|}{\|G(t)\|}\to0.                       \tag{6}
$$
Indeed the growing exponential in the bound on $B_b$ is at most $\epsilon^{-1+\delta}$ for some $\delta>0$, while $|b|=O(\log^2(1/\epsilon))$.

## 2. The Taylor orders cannot escape to infinity

Set $g(s)=G(t(s),\cdot)$, which never vanishes as a vector by the invertibility of the exponential. Use the norm above and the inner product linear in its first argument. Equations (5)–(6) give
$$
      g'=(-1+i\theta')Dg+E,\qquad
      \|E\|=o(\|g\|),\qquad |g(1)|=o(\|g\|),                        \tag{7}
$$
where $g(1)$ in the last estimate means evaluation in $z$ at 1. The functions $z^j/R^j$ form an orthonormal basis and $D$ has eigenvalues $j=0,1,\ldots$ on it. Put
$$
    q=\frac{\langle Dg,g\rangle}{\|g\|^2},\qquad
    V=\frac{\|(D-q)g\|}{\|g\|}.
$$
The quotient is real and nonnegative. Differentiation in $s$ gives
$$
        q'=-2V^2+2\Re\frac{\langle E,(D-q)g\rangle}{\|g\|^2}
                                   \le -2V^2+o(1)V.               \tag{8}
$$
The imaginary multiple of $D$ drops out. At any half-integer $q$ the distance to every Taylor order is at least $1/2$, hence $V\ge1/2$. On a sufficiently late tail the derivative in (8) is negative whenever $q$ is a half-integer. Thus $q$ stays bounded above by the next strictly larger half-integer from the start of this tail.

There must be a sequence tending to infinity on which $V\to0$, since otherwise (8) gives $q'\le-c<0$ eventually. Pass to a subsequence on which $q$ converges. Since $V$ bounds the distance of $q$ to the nonnegative integers from above, the limit is an integer $j$. For the unit vectors $g/\|g\|$, the sum of squared coefficients outside order $j$ tends to zero, since all those orders have distance at least $1/2$ from $q$ eventually. The absolute value of evaluation at $1$ therefore tends to $R^{-j}>0$ by continuity of that evaluation. This contradicts (7) and proves Theorem 1.

The proof gives a useful alternate case. If $tY(t)\to0$ and $h(t)\to\lambda\ne1$ with $|\lambda|<R$, any nonzero solution requires $\lambda^{j+1}=1$ for some $j\ge0$. Indeed $B_b\to0$ gives the small error in (7) without using the second zero. On the subsequence just obtained, $Je^{bJ}g$ evaluated at $h(t)$, after normalization, must have limiting absolute value $|\lambda^{j+1}-1|/((j+1)R^j)$.

## 3. A test on two planar obstacles

Let $D,D'$ be bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors. Use a real segment $[a,x_i)$ in the exterior of $D$, with $a<x_o<x_i$. At $x_i$ let $D$ have an analytic wall arc. At $x_o$ let $D'$ have an analytic wall arc exposed to the unbounded common exterior. Write $X=S_i(Y),X=S_o(Y)$ for the local holomorphic equations of these arcs. For a holomorphic parametrization $X=\gamma(u)$ of a wall at real $u$, the equation means $S(\overline{\gamma(\bar u)})=\gamma(u)$.

Use a real interval $v_o<v_i<v_*$. Suppose $Y(v)$ is holomorphic along $[v_o,v_*)$ and maps $[v_o,v_i]$ increasingly onto $[x_o,x_i]$ with positive derivative. The compositions $q_i(v)=S_i(Y(v))$ and $q_o(v)=S_o(Y(v))$ from their respective starting points continue holomorphically up to and including $v_*$, with
$$
 \begin{aligned}
  &q_o([v_o,v_*])\subset[a,x_i),\qquad
                 q_i((v_i,v_*])\subset[a,x_i),\\
  &q_i(v_*)=q_o(v_*)=a,\qquad q_i'(v_*)=q_o'(v_*)\ne0,\qquad
                 q_i\not\equiv q_o \ \text{near }v_* .
 \end{aligned}                                                       \tag{9}
$$
Allow $Y$ to be singular at $v_*$. Require
$$
              |(v-v_*)Y(v)|=o\!\left(\log^2(1/|v-v_*|)\right).
                                                                    \tag{10}
$$

**Theorem 2.** These two obstacles give different full complex patterns for every single plane wave at every $k>0$. The other parts of the obstacles need only preserve the stated arcs, segment and exposure conditions.

Indeed, if the patterns agreed, Rellich's lemma gives both zero identities for the total field of $D$. As in [Section 2 of the two-arc argument](two-local-arcs-and-two-waves.md), they hold on the same determination. Briefly, continue on a product neighborhood of compact subsegments of the fluid segment using the free-space Green representation in $X,Y$, taking the logarithms of $X-y$ and $Y-\bar y$ continuously along the segments for source points $y\in\partial D$. The germ at the analytic Dirichlet arc extends across $x_i$. At the endpoint of the segment one obtains a product germ over the whole horizontal interval by integrating $U_{XY}=-pU$ from two adjacent edges, one just before $Y=x_i$ and one in the analytic germ. The ordered integrals are bounded by a series $\sum C^j/(j!)^2$. This transports the outer zero to $v_i$ as the inner zero starts.

Continue $U_X$ in $v$ by the bounded integral equation in Section 1 with base point $q_i(v)$ on a fixed thin convex neighborhood of $[a,x_i]$. The primitive with value zero at $q_i(v)$ gives $U$. This works on every compact initial part up to $v_*$ because $Y'$ and the moving primitive are bounded there. The outer zero continues by the identity theorem. Near $v_*$ take $t=q_i(v)-a>0$ and $h(t)=(q_o(v)-a)/t$. This changes parameter regularly. By (9), $h-1$ has a zero of finite positive order, so (10) gives (2). The slice disks are available for any fixed $R>1$ sufficiently late. Theorem 1 gives a contradiction since a physical plane-wave total field cannot vanish identically.

## 4. An explicit family of nested pairs

Fix $0<r<1$, set $c=(r+1/r)/2>1$ and take
$$
 \begin{aligned}
  g(z)&=z+\delta(z+r)(z+1/r)(z+c),\\
  F(w)&=w+\eta\,\frac{\log(1+r/w)}{w+r},
 \end{aligned}                                                       \tag{11}
$$
where $\delta>0$ and $|\eta|>0$ are sufficiently small real parameters. Take the logarithm given by its series at infinity on $|w|>r$. Let $D,D'$ be the solids bounded by $F(e^{iu})$ and $F(g(e^{iu}))$, respectively. These are strictly nested analytic Jordan domains, even strictly convex for sufficiently small parameters.

Here are the geometric checks. The polynomial $g$ is a small perturbation of the identity with derivative uniformly close to 1 on a disk containing $|z|\le1/r$. It is univalent there by integration on segments. For $|z|=1$,
$$
       \Re\frac{(z+r)(z+1/r)(z+c)}{z}
                        =2(c+\Re z)^2>0.
$$
Thus $|g(z)|>1$ there, and $g$ has one zero inside by Rouché for small $\delta$. It follows that the bounded image contains the closed unit disk. The perturbation in $F$ has the form $\eta H(1/w)$ for $H$ holomorphic on a neighborhood of the closed unit disk with bounded derivative. Its divided differences on $|w|\ge1$ have modulus less than one for small $|\eta|$, since $|1/w_1-1/w_2|\le |w_1-w_2|$. This proves univalence on the exterior and the asserted nesting. Strict convexity follows by $C^2$ convergence to circles.

Use the leftmost real wall points and put
$$
   v_o=g(-1),\quad v_i=-1,\quad v_*=-r,\qquad
   x_o=F(v_o),\quad x_i=F(-1),\quad a=F(-1/r),\quad Y(v)=F(v).
$$
The negative real interval $[a,x_i)$ is free by exterior univalence and monotonicity. The continued reflections are
$$
               q_i(v)=F(1/v),\qquad q_o(g(z))=F(g(1/z)).
$$
These formulas follow on the arcs by conjugation and then by holomorphy. On $[-1/r,-r]$ the map $g$ is increasing and fixes both endpoints. As $z$ increases from $-1$ to $-r$, $g(1/z)$ decreases from $v_o$ to $-1/r$. This proves the range assumptions and $q_o(-1)<q_i(-1)$, so the continuations are distinct. The two derivatives $g'(-r)$ and $g'(-1/r)$ agree because the cubic has its third root halfway between the other two. Hence
$$
                     q_i'(-r)=q_o'(-r)=-F'(-1/r)/r^2\ne0.
$$
Finally $|(v+r)Y(v)|=O(1+|\log|v+r||)$, which satisfies (10) even though the product is unbounded. One may also replace the logarithm in (11) by 1 for an ordinary simple pole, or by $\sin(1/(w+r))$ for an essential singularity bounded in the numerator along the required real approach. The same verification applies.

**What worked.** A primitive at the first zero removes the derivative of the large coordinate. The second, nearby zero makes the remaining term small relative to the solution. The differential inequality prevents mass from moving to arbitrarily high Taylor orders. A single surviving order cannot have zero value at the chosen base point.

**Where this stops.** The test requires continuation of the two zero identities on the same branch to the stated slices. It gives no reason that arbitrary nested walls must admit that continuation. Distinct limiting slopes at the scale of a simple pole require another argument.

[Checks](check_tangent_zero_curves.py) verify the commutator on Taylor monomials, the order estimate and the cubic example.
