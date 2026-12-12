# The two zero curves give a uniform continuation through the inner wall

This note removes the extra hypothesis on the first outgoing correction in [Section 5 of the annulus experiment](two-prescribed-annulus.md). It is local in the shapes and in the incident field. In particular the radius of the disk on which the incident field is given matters.

## Statement

Scale to $k=1$. Let $Z=cJ_1+sY_1$, with $c,s$ real and $c^2+s^2=1$, and let $a<b$ be two positive zeros of $Z$. They need not be consecutive. Put

$$
p_0=(c+is)J_1(r)e^{i\theta},\qquad
w_0=-isH_1^{(1)}(r)e^{i\theta},\qquad
u_0=p_0+w_0=Z(r)e^{i\theta}.
$$

Fix $L>b^2/a$. Suppose that regular Helmholtz solutions $p$ on $B_L$ tend uniformly to $p_0$, and two radial graphs $\Gamma_a,\Gamma_b$ tend in $C^2$ to the circles of radii $a,b$, respectively. Write $K$ for the interior of $\Gamma_a$. Let $w$ be the outgoing correction for $K$ at input $p$. Assume that $u=p+w$ also vanishes on $\Gamma_b$.

**Claim.** There is a fixed $h<a$, with $b^2/h<L$, such that $w$ continues to $r>h$ and the Fourier coefficients of $w-w_0$ on $r=h$ tend to zero in $\ell^1$. This holds for all sufficiently close data. We only assume the stated $C^2$ convergence of the walls.

Here and below a statement about convergence can equivalently be tested on arbitrary convergent sequences. All neighborhoods used in the proof can be chosen uniformly once the data are sufficiently close.

## 1. Following the outer zero down to the inner wall

Use independent complex variables $z=x_1+ix_2$ and $v=x_1-ix_2$. Let $U$ be the pair consisting of $u$ and its physical conjugate, each continued holomorphically. They satisfy

$$
U_{zv}=-U/4,\qquad
U_0(z,v)=Z(\sqrt{zv})\left(z/\sqrt{zv},\,\sqrt{zv}/z\right)^T .
\tag{1}
$$

All square roots are chosen near the positive radial values. Work in a narrow angular sector around any chosen radius, from $\Gamma_a$ out to a radius $L'$ strictly between $b^2/a$ and $L$. Use the reflected sector for $v$. On this product $U$ is holomorphic in the interior, is $C^1$ up to the two inner edges, and converges in that norm to $U_0$ on slightly smaller sectors.

Here are details justifying these estimates.

* On the real fluid side the difference $w-w_0$ is outgoing with boundary value $-p-w_0$ tending to zero in $C^{1,\alpha}$ on $\Gamma_a$, for $0<\alpha<1$. Uniform convergence away from the wall follows from the combined layer equation pulled back to the circle, as in [Section 2 of the finite observation proof](two-prescribed-finite-receivers.md). For an explicit uniform bound near the wall use the bounded layer densities in the combined field representation. The absolute double layer integral is bounded by integrating $C(1+\rho/(\rho^2+\xi^2))$ in local arclength $\xi$ at distance $\rho$ from the curve. The logarithm in the single layer is uniformly integrable. Boundary Schauder estimates on the uniformly $C^{1,\alpha}$ graphs now give $C^1$ convergence up to the wall. Interior derivative estimates give the corresponding convergence for $p$ on $B_{L'}$.
* The continuation on the product of open sectors follows from the regular Fourier series for $p$ and the outgoing layer representation on $\Gamma_a$. In the latter the logarithms of $z-y$ and $v-\bar y$ for each source $y$ have determinations on the simply connected sectors fixed by the physical diagonal. Equivalently one can continue the equation from the diagonal by characteristic integration.
* To see uniformity right up to the edges, join any $z$ and $\bar v$ in the physical sector by a curve $\gamma$ of uniformly bounded length, parametrized by arclength on $[0,l]$. Use radial segments and an intervening circular arc at a fixed larger radius. For $0\le s\le t\le l$ put $V(s,t)=U(\gamma(s),\overline{\gamma(t)})$. Its diagonal values and the separate first derivatives there are given by the physical field and gradient. With $A(s,t)=-\gamma'(s)\overline{\gamma'(t)}/4$,

$$
V(s,t)=V(s,s)+\int_s^t V_t(q,q)\,dq
       -\int_s^t\int_s^q A(r,q)V(r,q)\,dr\,dq .
$$

  Iteration is bounded by the series with terms $(l/2)^{2j}/(2j)!$. Integrating (1) once also bounds $U_z,U_v$ using the physical derivatives at the two endpoints. These formulas for $U-U_0$ give the asserted convergence. Taking the radial and circular paths continuously up to the endpoints gives continuous traces, including where both coordinates are on the inner edges.

At $v=b^2/z$ the first component of $U_0$ has a simple zero as a function of $v$. By uniform convergence and a small circle about that zero, there is a unique nearby zero $v=T(z)$ of the first component for all $z$ from the inner edge to just outside the outer circle. The circles used in the $v$ variable lie strictly inside its sector after slightly narrowing the $z$ sector. The graph is holomorphic inside and $C^1$ up to the edge, by the simple-root equation. On $\Gamma_b$ it equals $\bar z$. Consequently the second component vanishes on this same graph by the identity theorem. At every point $z$ on $\Gamma_a$ we thus have

$$
U(z,\bar z)=U(z,T(z))=0,\qquad T(z)=b^2/z+o(1).
\tag{2}
$$

The strict margin $L>b^2/a$ ensures access to this second zero.

## 2. Continuing the first coordinate

Parametrize the inner edge by $\xi=\bar z$ for $z\in\Gamma_a$. Write

$$
z(\xi)=\bar\xi,\qquad B(\xi)=T(z(\xi)),\qquad
Y(\xi)(v)=U(z(\xi),v).
$$

Derivatives in $\xi$ on the boundary mean derivatives along the curve divided by the complex velocity of $\xi$. Put $q=Y_v(\xi)$ and $r=Y_v(B)$, suppressing the first argument of $Y$. Differentiating the two zeros and integrating (1) gives

$$
\begin{aligned}
 r B' -\tfrac14 z'\int_\xi^B Y(v)\,dv&=q,\\
 \frac{dY}{d\xi}(v)&=-q-\tfrac14 z'\int_\xi^v Y(t)\,dt .
\end{aligned}
\tag{3}
$$

The first line is a pair of scalar equations for $B',z'$. At the circular pair, the two vectors $q,r$ are nonzero multiples of $(z/a,a/z)^T$ and $(z/b,b/z)^T$, respectively. Their determinant is nonzero since $a\ne b$. Also $z'=-a^2/\xi^2\ne0$ at the circular pair. By the first line the matrix with columns $r,-\frac14\int_\xi^B Y$ is therefore invertible there, uniformly in the starting angle. It stays invertible in a fixed neighborhood.

We spell out the uniform continuation step because pointwise analyticity of each wall would not give a common inner radius. Take a simply connected reflected sector $V$ with its inner edge on the conjugate of $\Gamma_a$, containing the short starting arc in its boundary and the possible $B$ values a fixed distance inside. Give $Y$ the Banach norm $\sup_V|Y|+\sup_V|Y_v|$ with continuous extension of both terms to the closure. The path lengths for primitives in $V$ are bounded uniformly. Evaluation of $Y_v$ at $\xi$ has norm at most one, even on the edge. Evaluation at $B$ and its derivatives in $B$ have uniform bounds by Cauchy's formula on an interior disk. Thus solving the first line of (3) and substituting in the second gives a bounded, uniformly locally Lipschitz right hand side in $(B,z,Y)$ near the circular data, continuous in $\xi$ for each state and holomorphic in the interior. Its boundary differential equation holds in the indicated Banach norm since $U_{zv}=-U/4$ is continuous there.

For clarity on the geometry of integration, rotate so the inner edge is a graph $x=f(y)$ with exterior $x>f(y)$, on a short interval with uniformly bounded slopes. Intersect with $|y|<\delta$ and $x<f(0)+C\delta$, taking $C$ larger than twice the slope bound plus two. Every point of the closure can be joined to the starting point on the edge by a path of length at most $C'\delta$ in the closure, by using a vertical segment to the right of the graph and two horizontal segments. The domain is simply connected. Primitives of continuous functions holomorphic inside extend to the edge by the same short-path estimate locally, and integration along the edge follows by approximation from inside. These facts also hold for Banach-valued functions.

For fixed sufficiently small $\delta$ the integral equation of (3) is a contraction on a closed ball about the initial state in the space of continuous functions on this closure holomorphic inside. The length bound makes both the displacement and Lipschitz constant small. The solution agrees on the edge with the given state by uniqueness there. The circular solution on the same patch is $z_*(\xi)=a^2/\xi$, $B_*=b^2/z_*$ and $Y_*(v)=U_0(z_*,v)$. The starting data converge in the stated norms by Section 1. The contraction estimate and then (3) give uniform convergence of the states and their first derivatives to the circular ones. This is the independent-vector case of the [two-zero continuation argument](../scratchpad2/finite-wall-free-characteristic.md).

In particular $z(\xi)$ maps a one-sided patch of fixed size to the **inside** of $\Gamma_a$, and equals $\bar\xi$ on the edge. To justify a uniform inverse, the graph patches have paths of length at most a uniform constant times the distance between their endpoints after shrinking the patch. Connect two points by raising the $x$ coordinate if necessary by at most the slope bound times their $y$ separation. On a sufficiently small patch $z'$ is uniformly close to one nonzero constant. Integration on these paths gives upper and lower Lipschitz bounds. The boundary correspondence and the orientation of a holomorphic map put the image on the inner side, and the image of the other three edges remains a fixed distance from the starting point. This gives an inverse on a uniform inner half-neighborhood.

For a fixed interior $v_0$ near the conjugate inner edge, $Y(\xi(z))(v_0)$ now extends $U(z,v_0)$ across the inner wall, with uniform convergence to its circular value. The traces agree, so gluing is justified by Morera's theorem. Reflection and interchange of the two components give the same extension of $U(z_0,v)$ with $z_0=\bar v_0$. Here $z_0,v_0$ are fixed anchors chosen close enough to the point under study to lie within the two continuation disks and strictly on the fluid side.

On the product of those disks recover $U$ by

$$
U(z,v)=U(z,v_0)+U(z_0,v)-U(z_0,v_0)
         -\tfrac14\int_{z_0}^z\int_{v_0}^v U(s,t)\,dt\,ds .
$$

The iterated integrals converge by the factorial bound in both variables and agree with the original solution on the fluid side. This gives uniform convergence in a real collar across the inner wall. A finite cover of the limiting circle suffices. The physical extensions agree on overlaps by analytic uniqueness, taking narrow overlapping angular sectors with a common radial collar.

Choose $h<a$ in this collar, close enough to $a$ that $b^2/h<L$. Subtract $p$ to obtain the desired continuation of the outgoing correction. On $r=h$ the traces converge in $C^2$ by interior estimates, hence their Fourier coefficients converge in $\ell^1$. Separation of variables in the continued annulus identifies the radial coefficients with the original outgoing Hankel coefficients. This proves the claim.

## Consequence for two exact inputs

Use the crossing $a,b$ of orders $1,20$ in [the annulus experiment](two-prescribed-annulus.md). Suppose both local regular inputs converge uniformly on $\overline B_L$ to the two circular inputs there, and both solutions vanish on the same two $C^2$ graphs converging to the circles. Their four real parts, counting real and imaginary parts separately, remain independent on a compact subannulus by convergence. Hence the four eigenvalues in the isolated cluster all equal $1$.

By the claim, the first correction now satisfies the interior coefficient hypothesis in [Section 5](two-prescribed-annulus.md). More explicitly, the moving-wall equations for the first input determine the two graphs analytically in that input and one real parameter measuring its order-one outgoing coefficient. At the circular input changing the parameter follows the order-one radial zero curve. The derivative of the order-20 diagonal entry of the cluster matrix along that curve is nonzero by the different slopes. Setting this entry to $1$ fixes the parameter by the implicit function theorem. The cluster matrix used here is analytic also for the $C^2$ graph chart, since the pulled-back Dirichlet and mass forms are analytic in the deformation and their resolvent on the isolating contour is obtained locally by a norm-convergent inverse series.

It follows that **every such matching pair in a sufficiently small physical neighborhood lies on the same real analytic map of the first input into the two graphs**. The map gives necessary candidates. Its values need not satisfy the remaining cluster equations or the second input. In particular a first-order expansion of the first input in the uniform norm forces first-order expansions of both graphs in $C^2$, even along a sequence with no differentiability initially assumed.

**What worked.** Near these circles the conormals at the two different characteristic zeros are independent all the way around the inner wall. This gives a uniform continuation radius before applying the local moving-wall argument.

**What remains.** The proof needs the second complex zero to stay in a free sector and the determinant in (3) to stay nonzero. Those facts are available near the specified circular solution. The proof does not establish them for arbitrary pairs of physical obstacles.
