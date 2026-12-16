# Two merging zeros cannot escape more slowly than a simple pole

Work in the plane with $X=x_1+i x_2$, $Y=x_1-i x_2$ complexified independently. Let $U_1,U_2$ be two independent holomorphic solution germs of
$$
                  U_{XY}=-pU,\qquad p=k^2/4>0.
$$
Suppose along a path we have
$$
             U_j(a+t,Y)=U_j(a+y,Y)=0,\qquad j=1,2.                 \tag{1}
$$
The two zeros must be on the **same determination** of each solution. Assume the following.

* The two displacements $t,y$ tend to zero and are distinct. The path has a piecewise smooth parametrization off its endpoint, with $t,y,Y$ given by holomorphic germs of the parameter, $Y$ nonconstant. The solutions continue along the path on neighborhoods of the slices $|X-a|\le\delta$ for some fixed $\delta>0$.
* There is a decreasing scale $r=e^{-s}$, $s\to\infty$, such that
$$
      |t|\le r,\quad |y|\le r,\quad
      \max(|t|,|y|)\ge c_0 r,\quad |dt/ds|\le C r .                \tag{2}
$$
Here $c_0>0$, and the functions of $s$ are locally absolutely continuous. For example, when $y=O(t)$ and the $t$ path is regular with remaining length at most $C'|t|$, take a constant times this length. Alternatively, use the sum of the two remaining lengths if it is comparable to the maximum displacement. No derivative bound is imposed on $Y$.

**Theorem.** If
$$
                        \max(|t|,|y|)\,|Y|\longrightarrow0,        \tag{3}
$$
then $Y$ tends to a finite limit. More precisely,
$$
           Y=Y_*+O(r^{1/2}),\qquad y/t=\omega+O(r)
$$
for a root of unity $\omega\ne1$. In particular a logarithmic divergence is impossible. If the fields come from a single plane wave, use the complexifications of the real and imaginary parts separately. They are independent by [the real independence argument](two-prescribed-eigenspaces.md). Thus the exclusion already applies to **one** physical wave.

For **two prescribed distinct waves**, including opposite waves, there are four independent solutions. If $t$ is a regular local parameter along the path, (2) and the conclusion give the path hypothesis of [the bounded case](two-merging-zero-curves.md). Hence $Y,y$ and the fields on the slices extend holomorphically in $t$ through zero. In particular if $\omega$ has order $q$, one can choose a combination of the fields whose limiting slice has a zero of order at least $4q$ at $a$.

In the proof, the first zero controls how each solution changes with the scale. The second zero imposes the same scalar condition on two different orders of vanishing. The difference of the two conditions has a nonzero coefficient of $tY$. This lets us estimate $Y$ even if its derivative grows arbitrarily fast.

## 1. Evolution on a shrinking disk

Write $b=t/r$, $d=y/r$, $Z=-pY$, $B=rZ$, $T=tZ=bB$. A prime denotes $d/ds$. In particular $|b'|$ is bounded and $B\to0$. Use the operators
$$
           Df=z f'(z),\qquad J_b f(z)=\int_b^z f(w)\,dw
$$
where $f'(z)$ here denotes the complex derivative. Fix $R>1$ and give power series the Hilbert norm $\|f\|^2=\sum_{j\ge0}R^{2j}|f_j|^2$, where $f_j$ is the coefficient of $z^j$. Evaluation at $b$ and $J_b$ are uniformly bounded. At every sufficiently late parameter the functions we differentiate are holomorphic on a larger disk, by the slice hypothesis. This also holds after applying the exponential of $B J_b$, by using its convergent operator series on the larger disk.

Take any nonzero linear combination $U$ of the two solutions. Set
$$
           F(s,z)=U_X(a+r z,Y),\qquad H=e^{-B J_b}F .
$$
As $U(a+r z,Y)=rJ_bF$, the equation and the two zeros give
$$
          F'=-DF+(B'+B)J_b F,\qquad \int_b^d F(s,z)\,dz=0.         \tag{4}
$$
Here and below derivatives in $s$ are taken at fixed $z$. The function $F(s,\cdot)$ never vanishes identically. Indeed in the fixed horizontal disk the derivative $U_X$ evolves by the bounded equation
$$
             (U_X)'=Z'\int_{a+t}^{X}U_X(\xi,Y)\,d\xi
$$
at fixed $X$. Zero initial data force the whole slice to vanish locally, including $U$ by (1). The variation of $Y$ and the identity theorem would give the zero germ. The same argument works at a critical parameter by first using the local holomorphic parameter in the equation.

An exact change of unknown removes $B'$ and gives the equation
$$
 \begin{aligned}
    H'&=-D H-(b-b')B\,\Psi_b(B)\,H(b),\\
    \Psi_b(B)&=\int_0^1 e^{-v B J_b}1\,dv=1+O(|B|).
 \end{aligned}                                                     \tag{5}
$$
Indeed $[D,J_b]f=J_bf+b f(b)$, $(J_b)'f=-b'f(b)$, and evaluation at $b$ is unchanged by $e^{v B J_b}$. Integrating the commutator gives $e^{-B J_b}D e^{B J_b}H=DH+BJ_bH+bB\Psi_b(B)H(b)$. Differentiating the exponential in $F=e^{BJ_b}H$ contributes $B'J_bH-b'B\Psi_b(B)H(b)$ after multiplication by $e^{-BJ_b}$. Substitution in (4) proves (5).

## 2. Two distinct leading powers

We give the details since no bounds on the continued fields at infinity are assumed. The perturbation of $-D$ in (5) has norm at most $\epsilon(s)\to0$, uniformly for all combinations. For any integer $m\ge0$ let $L$ be the norm of the coefficients of $H$ through degree $m$, and $K$ the norm of the rest, with the weights above. Then
$$
             L'\ge-mL-\epsilon(L+K),\qquad
             K'\le-(m+1)K+\epsilon(L+K).
$$
These hold almost everywhere by the norm derivative formula, including almost every point of the zero set of either norm. Choose $S$ so that $4\epsilon<1/2$ for $s\ge S$. Once $K\le L$, it stays so, with strict inequality at every later time. Indeed $(K/L)'\le-K/L+\epsilon(1+K/L)^2$, strictly negative near equality. In this case $K/L\to0$ by integration. If $K>L$ forever then $(L/K)'\ge L/K-4\epsilon$, and integration toward infinity gives $L/K\to0$.

For each solution some finite cutoff satisfies $K\le L$ already at $S$. Let $n$ be the least cutoff for which this occurs at some $s\ge S$. Applying the alternatives at $n$ and, for $n>0$, at $n-1$ shows that
$$
                     G_n=H/H_n\longrightarrow z^n                  \tag{6}
$$
in norm, where $H_n$ denotes the scalar coefficient. The denominator does not vanish for large $s$.

Choose the smallest such $n$ among nonzero combinations. There exists another combination with leading degree $m>n$. Indeed at each member of a sequence of times tending to infinity choose a unit vector of combination coefficients making $H_n=0$ then. At that time $K>L$ for cutoff $n$, by minimality at cutoff $n-1$ (or by nonvanishing if $n=0$). Pass to a convergent subsequence of unit vectors. The limiting combination can never enter $K\le L$ for cutoff $n$, since strict inequality at a later fixed time would persist for the nearby combinations. This proves the assertion.

Apply the second identity of (4) to $e^{BJ_b}G_n$. The divided integral, obtained by dividing by $d-b$, tends uniformly in the endpoints to the corresponding divided integral of $z^n$, in the sense that their difference tends to zero. At a limiting pair with $d=b$ this last integral is $b^n\ne0$ by (2). Otherwise $d^{n+1}=b^{n+1}$ at the limit. Thus both $|b|$ and $|d|$ stay bounded away from zero, and by continuity
$$
              h=d/b\longrightarrow\omega\ne1,\qquad
                   \omega^{n+1}=\omega^{m+1}=1.                     \tag{7}
$$
In particular $n,m\ge1$. We can now use $|B|\le C|T|$ and $c=1-b'/b=-t'/t$, a bounded function. For each fixed real $\mu$,
$$
    \left|\exp\left(\mu\int_u^s c(v)\,dv\right)\right|
       =|t(u)/t(s)|^\mu\le C_\mu e^{\mu(s-u)}.                     \tag{8}
$$

## 3. The two scalar equations

For $j=n,m$ write
$$
             G_j=z^j+b^j A_j+V_j ,
$$
where $V_j$ has zero coefficients at 0 and $j$. Here $A_j$ is scalar. Set
$$
       \eta=|T|+\sum_{j=n,m}(|A_j|+\|V_j\|)\longrightarrow0 .
$$
Differentiating the normalized solution in (5) gives
$$
 \begin{aligned}
 G_j'&=(j-D)G_j-(b-b')B\,G_j(b)
                           \big(\Psi_b(B)-[\Psi_b(B)]_j G_j\big)\\
     &=(j-D)G_j-c b^j T\,1+O(|T|\eta).
 \end{aligned}                                                     \tag{9}
$$
The last equality uses $j>0$ and (5). Consequently
$$
 \begin{aligned}
    A_j'&=c j A_j-cT+O(|T|\eta),\\
    V_j'&=(j-D)V_j+O(|T|\eta).
 \end{aligned}                                                     \tag{10}
$$
The constant coefficient equation uses $(b^j)'/b^j=j(1-c)$.

Change variables $z=bv$ in the zero integral of (4) and divide by $b^{j+1}$. On this segment the first three terms of the normalized integrand are
$$
                 v^j+A_j+T\,\frac{v^{j+1}-1}{j+1},
$$
with error $O(\|V_j\|+|T|\eta)$. Indeed these come from $G_j+BJ_b G_j$, and the segment in $z$ stays inside the unit disk. The leading integral has a simple zero at $\omega$, so $h-\omega=O(\eta)$. Since
$$
 \int_1^\omega \frac{v^{j+1}-1}{j+1}\,dv=-\frac{\omega-1}{j+2},
$$
we obtain
$$
       0=\frac{h-\omega}{\omega}
           +(\omega-1)\left(A_j-\frac{T}{j+2}\right)
           +O(\|V_j\|+\eta^2).
$$
Subtract the two equations. For $A=(A_n,A_m)^t$,
$$
    A_n-A_m=\Delta T+\mathcal R,\quad
    \Delta=\frac1{n+2}-\frac1{m+2}\ne0,\quad
    |\mathcal R|\le C(\|V_n\|+\|V_m\|+\eta^2).                      \tag{11}
$$
It follows from (10) that
$$
   A'=c M A+O(\|V_n\|+\|V_m\|+\eta^2),\qquad
   M=\begin{pmatrix}n&0\\0&m\end{pmatrix}
                 -\frac1\Delta\begin{pmatrix}1&-1\\1&-1\end{pmatrix}.
                                                                    \tag{12}
$$
The eigenvalues of $M$ are $-2$ and $n+m+2$, since its trace is $n+m$ and its determinant is $-2(n+m+2)$. The negative eigenvalue being strictly below $-1$ will be important.

## 4. From a small product to a bounded coordinate

Increase $S$ as necessary. In (10) integrate the modes of degree above $j$ forward from $S$ and those below $j$ backward from infinity, using boundedness there. The diagonal operators on these two sets of coefficients have norms bounded by $e^{-|s-u|}$ in the respective directions. Therefore
$$
       \sum_j\|V_j(s)\|\le C e^{-(s-S)}
             + C\int_S^\infty e^{-|s-u|}\eta(u)^2\,du.              \tag{13}
$$
In (12), diagonalize $M$ and apply (8), integrating the negative mode forward and the positive one backward. This gives
$$
 |A(s)|\le C e^{-2(s-S)}+
      C\int_S^\infty e^{-2|s-u|}
              \left(\sum_j\|V_j(u)\|+\eta(u)^2\right)du .            \tag{14}
$$
All constants are uniform for sufficiently large $S$, since the initial norms are bounded. Substituting (13) in (14) and using (11) to bound $T$ gives
$$
       \eta(s)\le C e^{-(s-S)}+C\eta(s)^2
                   +C\int_S^\infty e^{-|s-u|}\eta(u)^2\,du.          \tag{15}
$$
Here the convolution of $e^{-2|v|}$ with $e^{-|v|}$ is bounded by $2e^{-|v|}$ by the triangle inequality.

To see why this forces decay, set $\beta=3/4$ and
$$
           N(s)=\sup_{v\ge S}e^{-\beta|v-s|}\eta(v).
$$
Apply (15) at $v$, multiply by the weight and take the supremum. In the integral use
$e^{-\beta|v-s|}\eta(u)\le e^{\beta|u-v|}N(s)$. Hence
$$
 N(s)\le C e^{-\beta(s-S)}
            +C\left(1+\frac{2}{1-\beta}\right)
                  \left(\sup_{u\ge S}\eta(u)\right)N(s).
$$
Choose $S$ large enough to absorb the second term. Then $\eta(s)=O(e^{-3s/4})$. Returning to (15), the integral of $e^{-|s-u|}e^{-3u/2}$ is $O(e^{-s})$. Thus $\eta=O(r)$, proving boundedness of $Y$ and the stated bound for $h$.

For the limit, the error in (10) is now $O(r^2)$. In $V_j$ only the coefficient at degree $j+1$ has decay exponent one. Integrating its equation and then the remaining modes as in (13) gives constants $L_j$ with
$$
                 V_j=L_j r z^{j+1}+O(r^{3/2}).
$$
Indeed the other stable modes cost $O((1+s)e^{-2s})$, and the unstable ones $O(e^{-2s})$. In the normalized integral the displayed term adds $L_j t(\omega-1)/(j+2)$, since $\omega^{j+1}=1$. Consequently $\mathcal R=\gamma t+O(r^{3/2})$ in (11), with $\gamma=L_m/(m+2)-L_n/(n+2)$. Substituting this in (10) gives
$$
              A'=c M A+c t\,v_*+O(r^{3/2}),
       \qquad v_*=\frac{\gamma}{\Delta}\binom{1}{1}.
$$
Since $-1$ is not an eigenvalue, solve $(-I-M)A_*=v_*$. Subtract $t A_*$ and use $t'=-ct$ and (14) with forcing $O(r^{3/2})$ to get $A=tA_*+O(r^{3/2})$. By (11) the same expansion holds for $T$ with a scalar leading coefficient. Dividing by $-pt$ proves the finite limit with the asserted error.

## 5. Powers of logarithms and lower order poles with any winding

Use the planar wall accesses in [the winding theorem](same-endpoint-on-different-sheets.md), Section 1. Suppose on a common local parameter disk about $w=0$ the two horizontal coordinates $q_o(w),q_i(w)$ are holomorphic through zero, distinct as germs, with $q_o(0)=q_i(0)=a$ in the physical exterior. Let $l$ be the smaller of the two orders of $q_o-a,q_i-a$ at zero. Suppose
$$
                       Y=w^{-h_0}\sum_{j=0}^L P_j(w)(\log w)^j,
$$
where $0\le h_0<l$ is an integer and the coefficients are holomorphic through zero. Write $J$ for the largest index with $P_J(0)\ne0$, assumed to exist. Require $h_0+J>0$, so $Y$ diverges on a radius. Assume one access to the punctured disk, with continuation on its logarithmic cover. The horizontal images of a small disk are in a disk about $a$ in the exterior.

**Corollary.** These two walls cannot match at even one prescribed wave. The solid may have several components. There is no condition on the relative winding of the horizontal paths.

First we verify the two opposite escapes in the winding theorem. Start at a late point $w_0$ in the parameter disk. In each case the horizontal tracks have finite length and the same respective lifts for the two choices, since they lie in a single exterior disk and have bounded derivatives in $w$.

* If $h_0>0$, take two radial approaches differing in argument by $\pi/h_0$, using a bounded turn first. Put $w=e^{-u+i\theta}$. The leading term of $Y$ is $P_J(0)(-1)^J e^{-ih_0\theta} e^{h_0u}u^J$, and $|dY/du|\le C e^{h_0u}u^J$. The leading terms on the two paths are opposite.
* If $h_0=0$ and $J\ge2$, use $w=w_0\exp(-u e^{\pm i\pi/(2J)})$. The leading terms are $\pm i(-1)^J P_J(0)u^J$, with $|dY/du|=O(u^{J-1})$.
* If $h_0=0$ and $J=1$, continue along $w=w_0\exp(-u\pm i u^2)$. Then $Y=\pm iP_1(0)u^2+O(1+u)$ and $|dY/du|=O(1+u)$.

In all cases terms with vanishing coefficient at zero gain an exponential factor in $u$ relative to the same logarithmic power with constant coefficient. Differentiating preserves exponential decay up to polynomial factors. The absolute value of the leading term is a valid increasing parameter in (1) of the winding theorem. Equation (8) and its proof there show that the entire difference of the two horizontal determinations vanishes for the physical field. This is true for the complexified real and imaginary parts as well. In detail, at the physical starting slices the outgoing layers at every nonzero winding vanish individually outside their sources. Their complex conjugates vanish there too. The remaining layers have zero relative winding, so the real and imaginary parts continued separately have identical germs at the two lifts. Equality persists by continuation in the common vertical parameter, using the horizontal slice construction of Section 2 of that proof. Thus (1) uses a single determination.

Finally approach zero on a radius from $w_0$. Take $r$ a sufficiently large constant times $|w|^l$. This gives (2) by the convergent Taylor series, and (3) follows from $|w|^{l-h_0}(1+|\log w|)^L\to0$. The finite limit contradicts the assumed divergence.

**What worked.** Using a varying horizontal scale before eliminating the derivative of $Y$ gives a perturbation tending to zero even for unbounded $Y$. The second independent solution supplies the nonzero difference in (11). The [symbolic checks](check_subcritical_escape.py) test (5), the two integrals at the common root, and the eigenvalues in (12).

**What this leaves.** The argument requires two accessible common zeros. It gives no way to obtain such a continuation from arbitrary $C^2$ walls. When $tY$ has a nonzero limit, even the leading equation (5) can change. The proof does not exclude that case or prove general uniqueness for two prescribed directions.
