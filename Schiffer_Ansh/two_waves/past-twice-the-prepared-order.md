# The necessary cancellation extends strictly past twice the prepared order

This continues the [quadratic calculation](quadratic-obstruction-to-distant-arrays.md). We use its notation and assumptions (1). In particular $K,W$ are planar sound-soft central components approaching the circles $a,b$ of orders 1 and 20. The local incident fields $p_j$ are regular in $B_{8M}$, are bounded there by $\exp(o(M))$ and differ from the circular inputs by at most $\exp(-(1-o(1))M\log M)$ in a sufficiently large fixed disk. Write $f_{j,m}$ for the coefficients of these differences in $J_{|m|}(r)e^{im\theta}$.

**Theorem.** If both outgoing corrections agree for the two components, there is a constant $\epsilon>0$ such that, for all sufficiently large $M$,
$$
 |f_{j,m}|\le \exp(-\epsilon M),\qquad
  |m|\le (2+\epsilon) M,\quad j=1,20.                              \tag{1}
$$
The constant may be chosen independently of the sequence for this crossing and fixed disk. The threshold in $M$ may depend on the sequence. In particular the incident plane-wave coefficient at order $2M$ must still be cancelled to exponential accuracy by the radiation from any common auxiliary obstacles in the application of the [previous theorem](quadratic-obstruction-to-distant-arrays.md).

The quadratic proof separated slopes below $2$ from sums of two slopes at least $1$. That separation is lost at the endpoint. The new point is to change the angular variable before taking a limit. In the resulting equations one can use the terms of degrees three and four. The last step is a finite [interval calculation](check_endpoint.py).

## 1. Normalize at the first possible failure

If (1) fails, by taking a subsequence we may assume there is an order $|m|/M\to u\le2$ with $|f_{j,m}|\ge\exp(-o(M))$. Indeed if no single constant works, use $\epsilon=1/n$ and choose one sufficiently late violation in each sequence so that the graph distances and the two error parameters denoted by $o(1)$ in the assumptions tend to zero. The fixed-disk bound and the Bessel series exclude $u<1$.

Adjoin the two conjugate rows as in the quadratic calculation. Use row order $j=1,-1,20,-20$ and relative angular order $\ell=m-j$. By conjugation the violating order can be taken positive. Retain only
$$
        d_M M\le \ell < 19M/4,\qquad d_M\uparrow1,
$$
where $d_M<1$ approaches 1 sufficiently slowly. Work with polynomials in $w$ and discard all powers $\ell\ge19M/4$ in products. The product of five positive perturbations then vanishes for large $M$. Write
$$
 x_j(w)=\sum_\ell z^\ell J_{\ell+j}(b) f_{j,\ell+j} w^\ell .
$$
Normalize by choosing $z>0$ so that $\max_{|w|=1}|x(w)|=1$ in the Euclidean vector norm. We may choose $z\le(4+o(1))M/(eb)$. Indeed the logarithm of the weight at $z=2\rho M/(eb)$ divided by $M$ is $t\log(\rho/t)+o(1)$ for $t=\ell/M$. Choose $\rho\downarrow2$ sufficiently slowly to make the violating entry larger than 1, then decrease $z$. The regular coefficients are bounded by $\exp(o(M))$ in this range by Section 2 of the quadratic calculation. Thus for any fixed $\eta>0$ all coefficients of $x$ with $\ell>(2+\eta)M$ are exponentially small.

Here and below a negligible error in the polynomial equations means that every retained coefficient is $O(M^{-N})$ for every fixed $N$. We recall three facts from Sections 2–3 of the quadratic calculation, with the changes needed for this normalization.

1. Analytic candidate graphs, outgoing traces and the rotation rule apply. After retaining the positive orders and weighting by $z^\ell$, the two outgoing traces transported to $b$ agree up to negligible error. In the proof there choose $1-d_M$ tending to zero so slowly that $(1-d_M)\log M\to\infty$ and $1-d_M$ dominates the $o(1)$ in the single-term bound (3) there. The discarded terms then cost at most $\exp(-(1-d_M)M\log M/2)$ even after transport by a fixed exponential. The tail above $6M$ and the Taylor remainder of degree six are smaller still.
2. The graph variables are the log displacements weighted by $z^\ell$ at $b$ and $(\lambda z)^\ell$ at $a$, with $\lambda=a/b$. The outgoing corrections at both circles use the same respective weights. The Taylor trace equations are exact in the truncated products. These statements use only the finite polynomial calculations, without evaluating the original infinite series on a displaced circle.
3. The graph and outgoing perturbation polynomials have coefficients bounded by a fixed power of $M$. In the block argument for (10) there, replace the small norm of $x$ by the bound 1. The uniformly bounded left inverse and the polynomial costs for each product give polynomial bounds by induction through the bounded number of blocks. The argument at this stage gives no uniform bound independent of $M$.

## 2. A variable common to the two walls

Use independent variables $\xi=(r/b)e^{i\theta}$ and $\eta=(r/b)e^{-i\theta}$. The field equation is $U_{\xi\eta}=-B U$ with $B=b^2/4$. Parameterize the outer boundary by $\xi=w$ and the inner one by the **same value of $\eta$**. If the two log displacements in this new parameter are $h,g$, put
$$
 v=g-h,\quad T=e^{2h}-1,\quad s_0=\lambda^2-1,\quad
 s_*=\lambda^2 e^{2v}-1.
$$
The points have coordinates
$$
 \left(w,\frac{1+T}{w}\right),\qquad
 \left(w(1+s_*),\frac{1+T}{w}\right).
$$
These are formal substitutions. In terms of the weighted outer and inner graphs $H,G$ of Section 1 they are determined by $h=H(w e^{-h})$ and $g=G(w e^{g-2h})$. Indeed the original inner angular argument is $\lambda w e^{g-2h}$, and $\lambda^\ell$ is already in $G$. Each successive substitution fixes one further degree. It costs at most a power of $M$ since each exponent being expanded is $O(M)$ and only four powers of a perturbation survive. All relative orders stay positive.

In each row take the reference total field plus the common outgoing perturbation, omitting the regular perturbation for now. Denote the field by $U_j$, with the weight of each relative order already included at $b$. For $s_0\le s\le0$ put
$$
 Y_j(s,w)=w^{-j}U_j\left(w(1+s),(1+T)/w\right),\qquad
 \Phi_j(s)=(1+s)^{j/2} Z_{|j|}(b\sqrt{1+s}).
$$
Thus $Y=\Phi+Y_+$ with $Y_+$ of positive orders. One may use the outer outgoing polynomial here and transport it to the inner wall. Equation (6) of the quadratic calculation and the bounded inverse of its multiplier give the correct inner polynomial up to negligible error.

The polynomial growth bound in $M$ for $Y_+$ holds with the **same exponent** for any fixed number of $s$ derivatives. To see this, an outgoing mode of order $n=\ell+j$ normalized at $b$ contributes, apart from its coefficient and $w^\ell$,
$$
 (1+s)^{n/2}(1+T)^{-n/2}
 \frac{H_{j,n}(b\sqrt{(1+s)(1+T)})}{H_{j,n}(b)} .
$$
Here $H_{j,n}$ is the order-$n$ Hankel function of the first kind for positive rows and the second kind for negative rows. The leading radial power cancels $(1+s)^{n/2}$, leaving $(1+T)^{-n}$. After this power is removed the ratio is bounded on a fixed complex neighborhood of $[s_0,0]\times\{0\}$ by the fixed-argument series. For example in the singular finite sum for $Y_n$ the terms after division by the first term have successive absolute ratios bounded by $C/((k+1)(n-k-1))$ for $0\le k<n-1$. The regular and logarithmic remainders are factorially small. Take a consistent square root there. Cauchy's estimates now give the claim for the four Taylor powers in $T$, since only the removed factor costs powers of $M$.

Write $D=w\partial_w$. Differentiation at fixed $s$ gives the exact equations
$$
\begin{aligned}
 D Y_{j,s} &=(1+s)Y_{j,ss}-(j-1)Y_{j,s}
                  +B(1+T-DT)Y_j,\\
 Y(0,w)&=-x(w)+E_0,\qquad Y(s_*,w)=E_a .                           \tag{2}
\end{aligned}
$$
In the first equation use $Y_{j,s}=w^{1-j}U_{j,\xi}$ and $D\eta=(DT-1-T)/w$. The last condition is expanded at $s_0$. The omitted inner regular perturbation $E_a$ is negligible by the factor $\lambda^{2\ell}$ in the regular transport. The outer correction $E_0$ consists of terms of degree at least two. Indeed for a regular input term its multiplier at the outer wall is
$$
 (1+T)^{-n/2}J_n(b\sqrt{1+T})/J_n(b).
$$
Its constant term is 1 and the next four Taylor coefficients are uniformly $O(1/M)$ after removal of the leading radial power, by the first-kind series. Thus each contribution to $E_0$ is a product of powers of $T$ with a diagonal multiplier of size $O(1/M)$ applied to $x$. The latter has supremum $O(M^{-1/2})$ by Cauchy-Schwarz on the coefficients.

## 3. Uniform bounds and a limit of the equations

We give details because the normalized inputs have size one and angular differentiation alone can cost a factor $M$. A polynomial is bounded through a cutoff if its coefficients strictly below that cutoff agree with those of a polynomial of degree $O(M)$ uniformly bounded on the unit circle. The representative must still have no frequencies below $d_M M$ for a positive perturbation. For functions of $s$ require these bounds also for each fixed derivative. This convention avoids taking sharp Fourier projections in the supremum norm.

Bounded representatives can be added and multiplied. On positive orders $D^{-1}$ divides the coefficient by $\ell$ and costs at most $1/(d_M M)$ in supremum norm, by integrating along a radius and using the zero of order at least $d_M M$. On bounded representatives $D$ costs $O(M)$ by the polynomial Bernstein estimate, or by Cauchy's estimate at distance $1/M$ using the degree bound. In particular $D^{-1}((Df)g)$ preserves boundedness. For $E_0$ the multiplier acts on $x$ itself, whose chosen representative already has norm 1.

We claim $h,v,Y_+$ are bounded through $19M/4$. Subtract the base equation in (2), apply $D^{-1}$ and integrate from 0 to $s$. The terms linear in the unknowns without a small multiplier give
$$
 Y_+(s)=-x-2B h\int_0^s\Phi(t)\,dt+\cdots,\qquad
 Y_+(s_0)+2\lambda^2 v\Phi'(s_0)=0+\cdots .                       \tag{3}
$$
Set $A_j=bZ'_{|j|}(b)$, $C_j=\lambda^j aZ'_{|j|}(a)$. We have $2\lambda^2\Phi'(s_0)=C$ and $-2B\int_0^{s_0}\Phi=C-A$. The latter follows by integrating the reference mixed derivative equation along $\eta=1$. Thus the two columns for $h,v$ after eliminating $Y_+$ are $C-A,C$. They have a fixed left inverse by the determinant in the quadratic calculation.

For precision, the omitted linear terms in the first equation of (3) are the integral of
$$
 D^{-1}\big((1+s)Y_{+,ss}-(\mathcal J-I)Y_{+,s}
                         +B Y_+ +2B h\Phi\big),
 \qquad \mathcal J=\operatorname{diag}(1,-1,20,-20).
$$
All other omitted terms are negligible errors or products of two or more perturbations, possibly with $D^{-1}((Df)g)$, or derivatives in $s$. Apply the fixed left inverse in (3) to write the tuple of unknowns as a known term plus a linear operator on the tuple plus the nonlinear terms. That linear operator costs $O(1/M)$ allowing two extra $s$ derivatives.

Induct through cutoffs $q(19M/20)$ for $q=1,\ldots,5$. For the first cutoff all perturbations vanish. At the next cutoff every nonlinear term can use the bounded representatives from the preceding one because each other factor contributes at least $d_M M>19M/20$. For $E_0$ one can always use the full $x$. The nonlinear terms are therefore bounded through the new cutoff. Iterate the linear equation a fixed number $N$ of times. The finite sum has bounded representatives. The remaining iterate on the actual tuple is bounded in norm by $C_N M^{-N}$ times a fixed polynomial in $M$, using the preliminary growth bound, which has exponent independent of the number of $s$ derivatives. Take $N$ larger than that exponent. This proves the induction including the asserted derivative bounds. Equivalently the finite sums use ordinary products without truncation, and any coefficients above the cutoff may be left in the representatives.

Choose $w_M$ on the unit circle where $|x(w_M)|=1$ and substitute $w=w_M e^{\zeta/M}$. The bounded representatives admit subsequential entire limits in $\zeta$, locally uniformly, also with the required $s$ derivatives by compactness on $[s_0,0]$. Indeed on the right half-plane a degree $CM$ costs at most $e^{C\Re\zeta}$ and on the left the lower order gives $e^{d_M\Re\zeta}$. Use the same letters for the limits. For $x$ we have
$$
 |x(0)|=1,\qquad
 |x(\zeta)|\le
 \begin{cases}
 e^{\Re\zeta}&\Re\zeta\le0,\\
 e^{2\Re\zeta}&\Re\zeta\ge0 .
 \end{cases}                                                       \tag{4}
$$
For the second estimate remove the exponentially small tail above $(2+\eta)M$ before taking the limit, then let $\eta\downarrow0$.

Write $O_\alpha$ for a bound $O(e^{\alpha\Re\zeta})$ on a sufficiently far left half-plane, uniform in the imaginary part. Derivatives preserve this bound on a slightly smaller half-plane. Each limiting perturbation is $O_1$. Equations for the representatives hold in the limit up to $O_{19/4}$ whenever all coefficients below the final cutoff agree and the expressions are bounded on the unit circle. Indeed the difference has a zero of order at least $19M/4$ after subtracting negligible errors. Apply this to the first equation of (2) divided by $M$, so $D/M$ becomes $\partial_\zeta$, and to its two boundary equations. In the boundary equations use the Taylor expansion through degree four, with the last evaluation at $s_0$ understood via this expansion. Contributions of degree five or higher are $O_5$. We get
$$
 \partial_\zeta Y_s=-B T' Y+O_{19/4},\qquad
 Y(0,\zeta)=-x+O_{19/4},\qquad Y(s_*,\zeta)=O_{19/4}.              \tag{5}
$$
Here $T=e^{2h}-1$ and primes on functions of $\zeta$ mean differentiation in $\zeta$. The error $E_0$ tends to zero on compact subsets using its bounded degree and the $O(M^{-1/2})$ estimate. We retain $Y(s,\zeta)\to\Phi(s)$ as $\Re\zeta\to-\infty$.

## 4. The four scalar equations

Define $I_T f(\zeta)=\int_{-\infty}^{\zeta} f(\tau)T'(\tau)\,d\tau$ along the horizontal line. It increases each nonnegative decay exponent by at least 1. Subtract the reference field
$$
 F_j(s,T)=\left(\frac{1+s}{1+T}\right)^{j/2}
              Z_{|j|}\big(b\sqrt{(1+s)(1+T)}\big)
$$
from $Y_j$. The reference field satisfies the differential equation in (5) exactly. The difference has zero limiting data at the left end, and value $-X_j+O_{19/4}$ at $s=0$, where $X=x+F(0,T)$. Integrate once in $\zeta$ and once in $s$ and iterate. This gives
$$
 Y(s)=F(s,T)-\sum_{k=0}^{3}\frac{(-Bs)^k}{k!} I_T^k X+O_{19/4}.
$$
The formula holds with fixed $s$ derivatives as well, by (2)–(5) with those derivatives. Thus substituting $s_*$ by Taylor expansion at $s_0$ gives, for $g=h+v$,
$$
\begin{aligned}
 X_j &= x_j+e^{-jh}Z_{|j|}(b e^h),\\
 X_j+\sum_{k=1}^3\frac{\beta^k}{k!} I_T^k X_j
      &= \lambda^j e^{j(v-h)} Z_{|j|}(a e^g)+O_{19/4},
 \qquad \beta=(b^2-a^2 e^{2v})/4 .                                \tag{6}
\end{aligned}
$$
In particular $\beta$ is outside the integrals. This equation keeps the change of angular variable even in the terms beyond degree two.

Write the four entire scalar coordinates of the limiting vector as
$$
 x=(C-A)p+Cq+\mathcal J(A-C)r+\mathcal J C\,s .
$$
From now on $s$ denotes the fourth coordinate. These columns are independent by the [four-column test](check_quadratic_band.py). Each coordinate satisfies (4) with a fixed multiplicative constant. Equation (6) gives $p=h+O_2$, $q=v+O_2$, and
$$
 r=p^2+O_3,\qquad s=q^2+O_3 .                                      \tag{7}
$$
Indeed the quadratic terms with $\mathcal J$ are $\mathcal J A h^2+\mathcal J C(v^2-h^2)$, and the other quadratic term is parallel to $C$. Thus $p=h+O_3$.

We will use the following form of the cubic term of $r$.
$$
 r=p^2+\alpha p^3+\delta q^3+O_4,\qquad
 -21<\alpha<-20,\quad -4<\delta<-3.                               \tag{8}
$$
To check the form, divide the radial Taylor series at a zero $d$ by $d Z'_{|j|}(d)$. The resulting series in $y=\log(r_{\rm radial}/d)$ is
$$
 y+\frac{j^2-d^2}{6}y^3-\frac{d^2}{6}y^4+O(y^5).                    \tag{9}
$$
This follows from the radial equation in the log variable. In the third coordinate all integral terms through degree three vanish since they are parallel to $C$ or $\mathcal J C$. Apart from multiples of $A,C$, the cubic terms are
$$
 \tfrac23\mathcal J^2 C(h^3+v^3)-\tfrac23\mathcal J^2 A h^3.
$$
Here one uses $(h+v)((v-h)^2/2+(h+v)^2/6)=2(h^3+v^3)/3$. Replacing $h,v$ by $p,q$ in the cubic terms and $h$ by $p$ in the square proves the form in (8).

## 5. Why no nonzero limit is possible

Put $t=e^\zeta$. By (4), (7) and Liouville's theorem, $r/t^2$ and $s/t^2$ are constants. Call them $P^2,Q^2$ with complex square roots. If $P\ne0$, (7) implies $p/t$ lies uniformly near one of $P,-P$ on a far left half-plane. Choose the sign using connectedness. Then $p-Pt=O_2$ and Liouville applied to $(p-Pt)/t^2$ gives
$$
 p=Pt+P_2 t^2 .
$$
If $P=0$, we get $p=O_{3/2}$. The same alternatives apply to $q,Q$.

We describe the finite operations used to make the remaining contradictions reproducible. Given $p,q$, compute $r,s$ through degree four by (6), (9). For fixed $h,v$ solve for $X$ by substitution starting with the right side of (6), three times, since every integral raises the degree. Compute $x$ and its four coordinates. Start $h=p,v=q$ and correct $h,v$ by adding the differences between the prescribed and the computed first two coordinates. Each step fixes the next degree, since the linear part is the identity. Three steps suffice. This also justifies the inversion with remainder $O_{19/4}$ for decaying analytic functions. In the difference of two nonlinear expressions each extra factor improves the exponent by at least 1, with derivatives estimated on a smaller half-plane. In particular the resulting coordinates are sums of homogeneous terms of degrees two through four in $p,q$ up to $O_{19/4}$. On terms $t^u,t^v$ the integration rule is
$$
             \int_{-\infty}^\zeta t^u\,d(t^v)
                       =\frac{v}{u+v}t^{u+v},\qquad u,v>0.          \tag{10}
$$

The [certificate](check_endpoint.py) uses this algorithm with doubled integer exponents through 8 to allow half powers. It refines the crossing by Newton iteration, then checks a fixed-matrix contraction in a box of radius $10^{-180}$ contained in the [original box](check_center_value.py). It uses interval arithmetic for the scalar bounds below and the determinant. No rounded-zero check is used to assert a polynomial identity.

**Both $P,Q$ nonzero.** Rescale $t$ by $P$ so the first coefficients are $1,z=Q/P$. This is just homogeneity in the powers of $t$ in (10). Denote the two outputs of the algorithm by $R(p,q),S(p,q)$. For $U=R,S$ set
$$
 c_U(z)=[t^3]U(t,zt),\qquad d_U(z)=[t^4]U(t,zt).
$$
The only possible second coefficients of $p,q$ are $a_2=-c_R/2$ and $b_2=-c_S/(2z)$ since $r,s$ have zero cubic coefficients. At degree four the two required zeros are
$$
 z^2\left(d_U+L_U a_2+N_U b_2+
 \begin{cases}a_2^2& U=R,\\ b_2^2& U=S.\end{cases}\right).           \tag{11}
$$
Here $L_U=[t^4]U(t+t^2,zt)-d_U-\mathbf1_{U=R}$ and $N_U=[t^4]U(t,zt+t^2)-d_U-\mathbf1_{U=S}$. These extract the cubic terms with one second coefficient inserted. Their degrees in $z$ are at most two, while $c_U,d_U$ have degree at most three and four respectively. Hence (11) gives polynomials of degrees at most eight and seven. Their leading coefficients are nonzero, and the determinant of the Sylvester matrix with coefficients in ascending order lies between $1.12\cdot10^{29}$ and $1.13\cdot10^{29}$. Thus no common complex root exists.

**$P\ne0$, $Q=0$.** Here $q=O_{3/2}$. It does not affect $r$ through order four, by (8) and the fact that any quartic term with a $q$ is $O_{9/2}$. Normalize $P$ to 1. The cubic equation gives $P_2=-\alpha/2$ in these units. The fourth coefficient of $r$ is then $d_R(0)-5\alpha^2/4$, strictly between 132 and 133 by the certificate. It must vanish.

**$P=0$, $Q\ne0$.** We have $p=O_{3/2}$ and $q=Qt+Q_2t^2$. Since $r=0$, (8) gives $p^2=-\delta Q^3 t^3+O_4$. As $\delta\ne0$, connectedness again gives
$$
            p=c t^{3/2}+O_{5/2},\qquad c^2=-\delta Q^3\ne0 .
$$
The coefficient of $t^{7/2}$ in $s$ must vanish. It comes only from the cubic terms with one $p$ and two $q$ factors, since the quadratic term is exactly $q^2$. It equals $c Q^2$ times a number between 111 and 112, as obtained by (10) with $p=t^{3/2},q=t$. This is impossible. The fractional powers here mean $e^{u\zeta}$, so comparing successive orders along the negative real axis suffices.

**$P=Q=0$.** Now $r=s=0$ and $p,q=O_{3/2}$. All cubic and higher terms are $O_{9/2}$ or smaller. Hence $p^2,q^2=O_{9/2}$, giving $p,q=O_{9/4}$. By (4), Liouville applied after division by $t^2$ forces both to be zero.

All cases contradict $|x(0)|=1$. This proves (1).

**What worked.** The common second coordinate of the two walls lets the mixed derivative equation carry the high outgoing harmonics from one wall to the other. The limiting equations keep the nonlinear terms that the quadratic calculation could discard below twice the prepared order. At the endpoint, the fourth-order obstruction and the separate half-power test exclude every possible limit.

**What remains.** The gain $\epsilon$ is obtained by compactness. The proof gives no numerical value for it. Inputs with substantial angular coefficients only much farther out, inputs without the high initial accuracy, and configurations far from these two reference circles are still outside this exclusion.
