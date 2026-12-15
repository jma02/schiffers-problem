# A zero-curvature test at denominator four

Use the planar setting of [the denominator-four bound](fractional-denominator-at-most-four.md). Two distinct incident plane waves at fixed $k>0$, possibly opposite, give four real fields whose column is continued in the independent coordinates $z=x_1+i x_2,w=x_1-i x_2$. Suppose a continued common zero curve reaches $(0,b)$ on the specified determination, with 0 on a $C^2$ physical wall, the tangent real, fluid above locally, and $b$ free in the conjugate exterior. Suppose $V_w(0,b)\ne0$. The leading displacement of the graph $w=b+t(z)$ is $\lambda z^\beta$, $\lambda\ne0$, with reduced denominator at most four.

**Theorem.** If the denominator equals four, the physical wall has zero curvature at 0 and $b$ is real. Moreover $V_w(0,b)$ is a nonzero **real** multiple of $V_w(0,0)$. The three remote orders $m$ greater than one are multiples of four, and their corresponding physical orders and leading coefficients satisfy
$$
                         H=\beta m,\qquad c_i\lambda^m=-a_i .      \tag{1}
$$

Consequently if the curvature is nonzero, or the free point $\bar b$ lies off the tangent, the only possible noninteger leading powers have denominator two or three. The conclusion applies to exact comparisons of the two prescribed waves whenever a continued common zero curve reaches such a contact. We make no assumption on the number or placement of other components.

## 1. Excluding the extra two orders

Set $r=\beta-1$, $p=k^2/4$. By [the physical-order theorem](physical-order-one-at-fractional-contacts.md) the minimum physical order is one, $r>1$, and the three distinct attainable remote orders $m>1$ are divisible by four. Either (1) holds, or every such row has
$$
                          H=\mu+2,\qquad \mu=\beta m .
$$
We first rule out the latter possibility. The notation $a_i,c_i$ refers to the coefficients of $V_i(z,0)$ at order $H$ and $V_i(0,b+v)$ at order $m$ for a row combination $V_i$. Write $C_i=c_i\lambda^m$ and $D=c_1\lambda/a_1$ for the constant from a row of remote order 1. In particular $D\ne0$.

Use $A_i(z)=V_i(z,b)$, $T=t(z)/(\lambda z^\beta)$ on the physical edge and
$$
            V_i(0,b+v)=c_i v^m(1+\gamma_i v+O(v^2)).
$$
The first fractional term in $-A_i/(C_i z^\mu)$ is at $\beta+1=2+r$, with coefficient $H a_i D/C_i$. This follows from (3) of the physical-order proof. That quotient has constant 1. As in (6) there,
$$
  \frac{-A_i(z)}{C_i z^\mu}
  =T^m\left(1+\lambda\gamma_i z^\beta T
        +p\lambda\left(\frac1{\mu+1}-\frac1{m+1}\right)z^{\beta+1}
        +o(|z|^{\beta+1})\right).                                \tag{2}
$$
In particular this formula for the remote terms uses only the leading $A_i(z)\sim -C_i z^\mu$. It holds also when the first fractional power on the left is exactly $\beta+1$. The displayed difference of reciprocals comes from integrating the first and second axis values once in the mixed equation.

Take logarithms near 1, divide by $m$ and subtract pairs of rows. The common $\log T$ drops out. Since $\beta$ is nonintegral and smaller than $\beta+1$, comparing at $\beta$ gives that $\gamma_i/m$ is common. The terms with $z^\beta T$ therefore cancel. At $\beta+1$ we find a constant $L$ independent of the row with
$$
       \frac{H a_i D}{m C_i}
          =L-\frac{p\lambda\,\beta(\beta-1)}
                            {(\mu+1)(\mu+\beta)}.                \tag{3}
$$
Here $2\beta>\beta+1$ excludes products of the displayed corrections.

We also use the third fractional power in the positive case of Section 2 of the physical-order proof. Its formulas (8)–(9) hold with $h=1$, $e=2$, $N=3$ and $Q=4$. They give
$$
              \frac{a_i D^3 H(H-1)(H-2)}{6m C_i}
                             =[z^{2+3r}]T .                      \tag{4}
$$
To recall why this coefficient is available, the physical parameter $x$ has $x/z=1-D z^r$ in the terms at $0,r,2r,3r$. Thus the normalized physical term at $2+3r$ is $-a_i D^3\binom H3$ in $A_i/z^\mu$. Each first-variable primitive adds a positive integer power. In the remote terms, a correction containing one copy of $r$ has at least one additional integer power and one with two or three copies has at least two. At $2+3r$ the only contribution from the remote terms is therefore the one linear in that coefficient of $T$, as in (9) there. The power $3r$ is nonintegral.

Since $H=\mu+2$, (4) makes the left side of (3) equal to $K/(\mu(\mu+1))$ for some common constant $K$. Hence three distinct positive values of $\mu$ are roots of
$$
         L\mu(\mu+1)(\mu+\beta)
               -p\lambda\beta(\beta-1)\mu-K(\mu+\beta).           \tag{5}
$$
For $L=0$ this is a nonzero polynomial of degree at most one, since its vanishing constant term would require $K=0$ and $p\lambda\beta(\beta-1)\ne0$. For $L\ne0$ its three roots would have sum $-(\beta+1)$, which is negative. Both cases are impossible. This proves (1).

## 2. The tangent and the curvature

We can now use [the tangent and curvature calculation](tangent-and-curvature-at-fractional-contacts.md), retaining the term it eliminated by comparing the third and fourth powers. We specify all the changes.

Choose three real rows corresponding to the three orders in (1), and one real row of order 1, by the real leading coefficients argument there. Write $e=pb$, $\ell=\lambda/D$ and use the physical conformal parameter $x$, $u=D x^r$, $z=Z(x)=x X$, $t(Z(x))=\ell x u S$. In a higher row put $G_i=V_i(Z(x),0)/(a_i x^H)$ and denote the analytic part $B_i$ in (4) of the tangent and curvature proof by
$$
             B_i(z)/a_i=b_{i,1}z^{H+1}+b_{i,2}z^{H+2}+\cdots .
$$
For the comparisons at $x^j u^l$, $j\le2,l\le3$, the two indices are determined uniquely by $j+lr$ since $3<4$ and $4r>2$. The expansions through $3r+2$ follow as in Section 1 there, taking the initial cutoff $3r+\epsilon<4r$. The mixed sum in the physical boundary equation gains two integer powers, so only the first three copies of $r$ enter it at these orders. No fourth fractional power is used.

At zero integer shift $X=1+u$, $S=1$, $G_i=1$ through the indicated degrees by (10) of the physical-order proof. Write
$$
 \begin{aligned}
     X&=1+u+x(A+B u+C u^2)+\cdots,\\
     S&=1+x S_1(u)+x^2(v_2+w_2 u+w_{22}u^2+w_{23}u^3)+\cdots,\\
     G_i&=1+xg+x^2(q+L_1u)+\cdots.
 \end{aligned}
$$
Here $g,q$ are real since the physical row is real and $a_i$ is purely imaginary. The coefficient comparisons are (7)–(13) of the tangent and curvature proof. In detail, at shift one, setting $a=1/(H+1)$, $c=\beta/(H+\beta)$ and $F_i=\ell\gamma_i$, we have
$$
           0=g+b_{i,1}(1+u)^{H+1}-e(a+c u)-m S_1(u)-F_i u
$$
through degree three. The ratio of the third to second binomial coefficients is $(H-1)/3$. Since $S_1$ is common and $H$ varies, $b_{i,1}=0$ for each row. Thus $S_1=v+w_1u$ and $g=e a+m v$. The quantities $a/m$ are distinct, so $e,v$ are real. Hence $b$ lies on the real line.

Row 1 gives $X$ of degree at most two at shift one as in (10) there. The third coefficient at shift two now gives
$$
                  b_{i,2}=\frac{m w_{23}}{\binom{H+2}{3}} .      \tag{6}
$$
Indeed the terms at this shift from the physical boundary equation have degree at most two, as do the first two primitives and all the remote terms other than $-m S_2$ with $S_2=[x^2]S$. At degree zero the same calculation gives
$$
 0=q+b_{i,2}-e\frac{g+2A}{H+2}
          +\frac{e^2}{2(H+1)(H+2)}-m v_2-\binom m2 v^2 .
$$
Taking imaginary parts, inserting (6) and multiplying by $H(H+1)(H+2)/m$ gives
$$
           6\Im w_{23}-2e\beta(H+1)\Im A
                            -H(H+1)(H+2)\Im v_2=0.                \tag{7}
$$
If $\Im v_2\ne0$, the three distinct positive values of $H$ would be roots of a cubic whose roots sum to $-3$. Otherwise the polynomial in (7) is affine and vanishes identically. Since $e\ne0$, we conclude
$$
                   \Im A=\Im v_2=\Im w_{23}=0 .
$$
The physical curve is $Z(x)=x+A x^2+o(|x|^2)$ since $r>1$, so its curvature vanishes.

Finally let $J=H(H+\beta+1)$. Comparing at $x^2u$ gives
$$
 \frac{w_2-2vw_1}{\beta}=
 \frac{(\beta-1)\big(p(1+\ell)+e^2/2\big)}{J+\beta}
    +\frac{e\big((\beta+1)(v-B)-e(\beta-1)/2\big)}{J}
    +\frac{6w_{23}}{\beta H(H+1)}.                              \tag{8}
$$
This is (13) of the tangent and curvature proof with $(H+2)b_{i,2}/(\beta m)$ restored by (6). All terms except possibly the left side and the term involving $\ell$ are real. Indeed the first row equations (10) there give $A=g_1^*+d-e/2$ and $B=2d-e\beta/(1+\beta)+v$ with $g_1^*$ real. Thus $d,B$ are real. Taking imaginary parts of (8) for two different $H$ forces $\Im\ell=0$. The first row has $V_{1,w}(0,b)=a_1/\ell$ and $V_{1,w}(0,0)=-a_1$, while both derivatives vanish on the three higher rows. This proves proportionality with real factor $-1/\ell\ne0$.

**What worked and what remains.** The first and third fractional powers eliminate the extra two orders without a fourth power comparison. In the remaining case, the missing fourth power leaves an unknown coefficient, but the imaginary parts of the equations still determine the tangent and curvature. The real part of (8) retains $w_{23}$, so we have no prescribed value of the derivative ratio. The theorem leaves denominator four possible at zero curvature and does not cover general integer contacts or multiple remote zeros.

The [checks](check_geometry_four.py) test the polynomial identities, the restored terms and the exponent ranges.
