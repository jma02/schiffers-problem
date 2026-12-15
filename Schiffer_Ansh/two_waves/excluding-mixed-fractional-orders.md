# A restriction on fractional powers at a wall for two prescribed waves

Let a planar sound-soft obstacle have $C^2$ boundary and connected exterior $E$. Fix $k>0$ and any two distinct incident plane wave directions, including opposite directions. Use $z=x_1+i x_2$, $w=x_1-i x_2$ as independent variables. Let $V$ be the continued column of the four real fields given by the real and imaginary parts of the two total fields. Then $V_{zw}=-p V$ with $p=k^2/4$.

If two obstacles give the same two full complex patterns, an analytic arc of the second boundary in $E$ exposed to the unbounded common exterior gives a common zero curve of this column. This follows from Rellich uniqueness and the sound-soft condition. We test continuations of such a curve without imposing a form on the obstacles or on auxiliary components.

## 1. Result

Use the setting of [fractional contact and the shape of the wall](fractional-contact-and-the-shape-of-the-wall.md). The first coordinate reaches $0\in\partial E$, the tangent is real with the fluid locally above, and the second coordinate reaches a free point $b\in E^*=\{\bar z:z\in E\}$. Fix the arriving determination, using a path in the second variable from the physical lift at 0 to the selected lift at $b$. Assume the remote zero is simple, $V_w(0,b)\ne0$. Thus the arriving common zeros lie on a graph $w=b+t(z)$ on a small fluid patch. Suppose its leading power is fractional,
$$
          t(z)=\lambda z^\beta+o(|z|^\beta),\qquad
          \lambda\ne0,\quad\beta=P/Q,\quad (P,Q)=1,\quad Q>1.       \tag{1}
$$
The earlier result proves existence of a leading power. An analytic wall would give a holomorphic simple graph through zero, so (1) concerns a nonanalytic wall. Powers use the upper fluid argument.

For each nonzero complex row combination $V_i$ define $h_i,m_i,a_i,c_i$ by
$$
 \begin{aligned}
      V_{i,z}(\bar s,s)&=h_i a_i s^{h_i-1}+o(|s|^{h_i-1})
                              &&\text{on the physical wall},\\
      V_i(0,b+v)&=c_i v^{m_i}+O(v^{m_i+1}).
 \end{aligned}                                                       \tag{2}
$$
The orders are positive integers and $a_i c_i\ne0$. There are four distinct attainable $m_i$, one of them 1, by independence and successive cancellation. Put
$$
         h=\min_i h_i,\qquad r=\beta-h,\qquad \mu_i=\beta m_i.
$$
We recall the necessary conditions of the earlier result. We have $r>1$, and every $m_i$ is $0$ or $1$ modulo $Q$. For all rows
$$
 \begin{cases}
    h_i=\mu_i-r,\qquad c_i\lambda^{m_i}=h_i a_i D,
                                 & m_i\equiv1\pmod Q,\\
    h_i>\mu_i-r,                 & m_i\equiv0\pmod Q,
 \end{cases}                                                       \tag{3}
$$
where $D\ne0$ is fixed. We use label 1 for a row with $m_1=1$, so $D=c_1\lambda/(h a_1)$.

**Theorem.** Suppose $Q\ge3$ and some attainable $m_i>1$ is $1$ modulo $Q$.

* If $Q\ge4$, **all four** orders are $1$ modulo $Q$.
* If $Q=3$, at most one distinct order is divisible by 3. Every row of that order must satisfy
$$
                h_i=\beta m_i,\qquad c_i\lambda^{m_i}=-2a_i .     \tag{4}
$$

Equivalently, when $Q\ge4$ the four distinct orders are either all $1$ modulo $Q$, or all three orders above 1 are multiples of $Q$. For example, $\beta=9/4$, $h=1$ and remote orders $1,4,5,8$ pass the previous congruence test but are impossible. The conclusion involves the continuation of the two fixed fields. It does not require a family of directions or competitors.

The key to the proof is to compare coefficients at the powers $r,2r,3r$ on the same conformal parameter. At $Q=3$ we use only $r,2r$. We first justify why the mixed differential equation and changes of parameter do not introduce other terms at these powers.

## 2. Expansions on a physical boundary parameter

Use a conformal coordinate $z=Z(\tau)$ on an upper half-disk for the fluid, with $Z(0)=0$, $Z'(0)=1$ and $C^1$ regularity up to the real diameter as in [the simple remote zero proof](finite-partners-at-a-simple-remote-zero.md). Write $x$ for the real parameter on the diameter. In formulas for expansions, $x^\nu$ means $|x|^\nu$ on the right and $e^{i\pi\nu}|x|^\nu$ on the left. Take $g_i(z)=V_i(z,0)$ on the physical lift and $A_i(z)=V_i(z,b)$ on the selected lift. We know
$$
       g_i(z)=a_i z^{h_i}+o(|z|^{h_i})
$$
by [the physical axis estimates](matching-orders-at-a-wall.md), Section 2. Define
$$
 X(x)=Z(x)/x,\qquad G_i(x)=g_i(Z(x))/(a_i x^{h_i}),\qquad
 T(x)=\frac{t(Z(x))}{\lambda Z(x)^\beta}.
$$
All three tend to 1. Rows can be taken in any finite list, including their real and imaginary parts when needed.

Let $I_0$ denote the primitive from 0 in the first variable on the fluid patch. Integration of the mixed equation gives
$$
 A_i(z)=B_i(z)+g_i(z)+\sum_{n\ge1}\frac{(-p b)^n}{n!}I_0^n g_i(z),
 \qquad
 B_i(z)=\left[\exp(-p z I)V_i(0,\cdot)\right]\!(b),                  \tag{5}
$$
where $I$ is the second-variable primitive from 0 on the chosen path. In particular $B_i$ is holomorphic through zero. This is the solution with the two axis values prescribed, obtained by summing iterated integrals. At the physical wall, for a **real** row the same formula with $b=\bar z$ on the physical lift yields
$$
       \Re\left(g_i(z)+\sum_{n\ge1}
                  \frac{(-p\bar z)^n}{n!} I_0^n g_i(z)\right)=0 .   \tag{6}
$$
Here the other axis data are the reflected conjugates of $g_i$. At the arriving graph, using the remote axes instead, put $f_i(v)=V_i(0,b+v)$ and let $I_v$ integrate from zero in $v$. The exact equation is
$$
 0=A_i(z)+f_i(t)+\sum_{n\ge1}\frac{(-p)^n}{n!}
        \left(t^n I_0^n A_i(z)+z^n (I_v^n f_i)(t)\right).          \tag{7}
$$
All these identities extend to the physical edge by continuity. The series converge by the iterated length bounds on the fixed and short paths. In particular on the edge
$$
               A_i(z)=-c_i\lambda^{m_i} z^{\mu_i}(1+o(1)).       \tag{8}
$$
Indeed the terms with $A_i$ in the sum of (7) are bounded by $O(|z|^{1+\beta})$ times its supremum over the edge segment from zero. Absorb this term first to bound that supremum by $O(|z|^{\mu_i})$ and then substitute back.

Here are details of the finite expansions used below. An expansion through order $s$ means a finite sum of the indicated powers $\le s$ plus $o(|x|^s)$. In each application the allowed powers are nonnegative, contain the integers through the cutoff, and are closed under addition through the cutoff. They have the form
$$
                n+jr,\qquad n,j\ge0\text{ integers},\quad j<Q.    \tag{9}
$$
At a cutoff below $Qr$ there is no ambiguity. For one shorter calculation we also admit a single terminal power $r+d<2r$ with $d>0$ and $d-r$ integral. This power is nonintegral for $Q\ge3$, distinct modulo one from $0,r$, and no product with another positive power stays within that cutoff.

**Integration and real boundary data.** Suppose $X,G_i$ have expansions through $s$. Write $z=Z(x)$. In (5), after division by $x^{h_i}$ the primitive sum has an expansion through $s+1$, truncated always to the current cutoff. Every term has an additional positive integer power from integration. In (6) the analogous gain is two. In fact
$$
      I_0 g_i(Z(x))=\int_0^x a_i y^{h_i}G_i(y)\,d Z(y).
$$
The remainder of $G_i$ is integrated against bounded $Z'$. For each known power integrate against the expansion of $Z$ by parts, differentiating the power, never the error in the expansion. The endpoint and integral errors are $o(|x|^{h_i+s+1})$. The same calculation iterates. Only finitely many terms matter by the length bounds. This also works with $A_i$ in (7) after its leading power is removed.

Equation (6) improves the expansion of $G_i$ from $s$ to $s+1$. Furthermore every noninteger power in $G_i$ so obtained comes from a term with at least **two** additional integer powers. To prove this for a real row expand the sum in (6) on each side, using the preceding integration rule. The conjugates in $\bar z$ change phases on the left. At each integer exponent the two sides still have the ordinary signed integer power, since no sum containing a positive number of copies of $r$ can be integral in the ranges used. At each noninteger exponent $\nu$ the two real coefficients on the two sides are the real parts of a unique multiple of $x^\nu$, since $\sin\pi\nu\ne0$.

For precision, the function $g_i(Z(\tau))$ is holomorphic on the upper half-disk and Lipschitz on its closure locally. Subtract the holomorphic powers just specified for its real part through order $h_i+s+1$ or the smaller desired order. The remaining real boundary data are $O(|x|^b)$ for some noninteger $b$ strictly above that order. This uses the full two-power gain, leaving room above the one-power improvement. If the desired order is the cutoff, all omitted terms in the finite products have strictly higher order. The data after subtraction are still Lipschitz, since the noninteger exponents before normalization exceed 1.

To see that only an ordinary Taylor polynomial is then needed through the desired order, denote the remaining real data times a smooth cutoff equal to 1 near zero by $v$. Subtract the Schwarz integral
$$
                 \frac1{\pi i}\int \frac{v(t)}{t-\tau}\,dt .
$$
The difference extends by reflection, since its real trace is zero. The integral has a boundary expansion through $\lfloor b\rfloor$ with error $O(|x|^b(1+|\log |x||))$ on the diameter. Indeed its coefficients use $v(t)/t^{j+1}$ for $0\le j\le\lfloor b\rfloor$. Outside $|t|\le 2|x|$ expand the kernel, bounding the remainder by direct integration. Inside, the subtracted terms cost $O(|x|^b)$ and the principal value is bounded by subtracting $v(x)$ and integrating $\min(C|t-x|,C|x|^b)/|t-x|$. The real trace term costs $O(|x|^b)$ as well. The continuous boundary formula follows by that same subtraction. This proves the improvement. For a complex row apply the result to its real and imaginary parts. Each nonzero part has physical order at least $h_i$ by (2) and the purely imaginary leading $a$ for a real row. Recombining and normalizing only adds nonnegative integer shifts.

**The first displacement.** We first obtain expansions of $X,G_i$ through $r$. In (5) for row 1, $B_1(z)=-a_1 z^h+O(z^{h+1})$ by (8) and $h<\beta$. At $z=Z(x)$ divide (5) by $a_1 x^h$. Its left side through order $r$ is just $-hD x^r$ by (8). On the right the term $B_1(xX)/(a_1 x^h)$ is analytic in $(x,X)$ near $(0,1)$ with derivative $-h$ in $X$ there. The other terms are $G_1$ and the normalized primitive sum. Thus given expansions through $s$ for $X,G_i$, those other terms are known through $\min(s+1,r)$, and the ordinary implicit function theorem gives $X$ to this same order. This is an inversion of an analytic scalar function with the other terms used as parameters. Taylor expansion of that inverse preserves the allowed powers and the little-oh errors. Starting at $s=0$ takes only finitely many steps.

At the power $r$ neither the normalized primitive sum nor $G_i$ has a term by the integer gains just proved. Thus $[x^r]X=D$. Converting (5) from $x$ to $z=xX$ now gives, on the edge for every row,
$$
 A_i(z)=P_i(z)-h_i a_i D z^{h_i+r}+o(|z|^{h_i+r}),                 \tag{10}
$$
where $P_i$ is an ordinary polynomial of degree $\le\lfloor h_i+r\rfloor$. Indeed the ordinary part of $xX$ has a local analytic inverse with derivative 1. Applying it to $z$ gives $x+D x^{1+r}+o(|x|^{1+r})$. Substitution in the leading $a_i x^{h_i}$ gives the displayed correction with a minus sign. All higher analytic powers of $x$ in $g_i$ or its primitives contribute changes only at strictly higher orders. Keep $B_i(z)$ in its original analytic variable throughout this conversion. This proof requires no differentiability of the boundary expansion in (1).

## 3. Comparing the first two fractional powers

Assume there is a row with $m>1$ congruent to 1 modulo $Q$ and a row with order $j$ divisible by $Q$. Here $m,j$ denote the **orders**, and we use subscripts on $h,a,c$ to specify a row of the indicated order in the comparison. For the latter row put
$$
       d_j=h_j+r-\beta j>0,\qquad d=\min(d_j,r).
$$
Since $d_j-r$ is an integer, $d$ is nonintegral. By (7)–(8),
$$
        \frac{-A_j(z)}{c_j\lambda^j z^{\beta j}}
                      =T(x)^j+O(|z|^\beta).
$$
Here the next term in $f_j$ costs $O(|z|^\beta)$ after normalization, and the mixed terms cost $O(|z|^{1+\beta})$. Since $\beta>r$, (10) and the analytic $j$th root at 1 give
$$
        T(x)=P_*(z)+K z^d+o(|z|^d),\qquad P_*(0)=1,\quad
 K=\begin{cases}
       h_j a_jD/(j c_j\lambda^j),&d_j\le r,\\
       0,&d_j>r,
    \end{cases}                                                    \tag{11}
$$
where $P_*$ is an ordinary polynomial. The integer leading order $\beta j$ is important to this step.

Extend the expansions of $X,G_i$ through $r+d$ using the same induction as before. In the equation for row 1 the left side of (5), after normalization, now equals
$$
                 -hD x^r X^\beta T(x)+o(|x|^{r+d}).
$$
Indeed the discarded relative order $\beta$ exceeds $d$. Substitute (11) with $z=xX$. At each improvement by at most one order, the factor $x^r$ means that the previous expansion of $X$ suffices since $r>1$. If $d<r$ the powers are the integers, $r$ plus integers, and the terminal power $r+d$. If $d=r$ they are (9) through $2r$. Neither list has an integer coincidence because $Q\ge3$. Consequently the proof of the integration and boundary estimates applies unchanged.

For a row of order $m\equiv1\pmod Q$ including $m=1$, (5) and (7) now give
$$
    G_m + \frac{B_m(xX)}{a_m x^{h_m}}
     +\frac1{a_m x^{h_m}}\sum_{n\ge1}\frac{(-p b)^n}{n!} I_0^n g_m(xX)
       = -h_m D x^r X^{\beta m}T^m + o(|x|^{r+d}).               \tag{12}
$$
Here $B_m(z)$ starts with $-a_m z^{h_m}$ by (8). If $d<r$, at $r+d$ the left side of (12) has only $-h_m[x^{r+d}]X$, and the right side has only $-h_m D m K$. Indeed $r+d$ is distinct modulo 1 from $0,r$, and products of two powers at least $r$ start higher. Comparing with $m=1$ forces $K=0$, contrary to (11). Thus $d=r$.

We detail the coefficient comparison when $d=r$, also for use at the next order. In expansions through $2r$ keep only the terms with exponents $0,r,2r$ and replace $x^r$ by a formal variable $v$. This preserves sums and products modulo $v^3$ since every term with a positive integer shift stays shifted. Use hats for this operation. We have $\widehat G_m=1$ and the normalized primitive sum disappears. Only $-\widehat X^{h_m}$ survives from $B_m/(a_m x^{h_m})$. Set
$$
          y=D v\widehat X^r,\qquad Y=1/\widehat X,\qquad U=\widehat T .
$$
The change from $v$ to $y$ has nonzero linear coefficient. For (12) it suffices to know $U$ through degree one, and (11) gives $U=1+(K/D)y+O(y^2)$. Dividing the projected equation by $\widehat X^{h_m}$ and using $\beta m=h_m+r$ gives
$$
                    Y^{h_m}=1-h_m y U^m+O(y^3).                 \tag{13}
$$
Write $Y=1-y-L_2 y^2+O(y^3)$ and $U=1+A y+O(y^2)$. The quadratic coefficient gives
$$
                   L_2=(h_m-1)/2+m A .
$$
Use $h_m=m\beta-r$ for two different orders $1,m$. It follows that
$$
                A=-\beta/2,\qquad L_2=-(1+r)/2 .                 \tag{14}
$$
Thus $K=-\beta D/2\ne0$. By (11), $d_j=r$ and $h_j=\beta j$. Substituting this into (11) gives $c_j\lambda^j=-2a_j$. This proves (4) for every row of order divisible by $Q$.

## 4. The next coefficient and the contradiction

For every row of order $j$ divisible by $Q$ we now have $h_j=\beta j$ and $B_j(z)=a_j z^{h_j}+O(z^{h_j+1})$ by (4), (5) and (8). We can expand $T$ through $2r$ by (5), (7) for this row. For $Q\ge4$ we can also extend $X,G_i$ through $3r$. We justify the two operations together.

Use the powers (9) through the desired cutoff, $2r$ for $Q=3$ and $3r$ for $Q\ge4$. As before improve $G_i$ by one order, and use row 1 to improve $X$. For row 1 the right side of (12) now requires the additional terms of (7) if they fall below the cutoff. Each term containing $t$ has the factorization $t=\lambda x^{r+h} X^\beta T$. The terms beyond the leading $f_1$ have at least one additional positive integer shift after normalization. More explicitly, terms from $f_1$ beyond its leading power have exponents $r+n\beta$ before expanding $X,T$, with $n\ge1$. Terms containing primitives of $A_1$ gain at least $\beta+1$ over the normalized $A_1$, whose expansion starts at $r$. Terms containing primitives of $f_1$ gain at least $\beta+1$ over the normalized $f_1$. The expansions of normalized $A_1$ come from (5). Thus all terms involving the old $X,T$ on this side have at least the factor $x^r$ and use only the preceding orders.

After improving $X,G_i$, solve (7) for $T$ with the row of order $j$, dividing by $a_j x^{h_j}$. The leading contribution from $f_j$ is $-2 X^{h_j}T^j$ with derivative $-2j$ in $T$ at the initial values. The rest of $f_j$ gains at least $\beta$ and the primitive terms gain at least $\beta+1$, now relative to order zero. They again use only preceding orders. Thus this scalar inversion improves $T$ to the new order. For the start of the induction, $X,G_i$ are already known through $2r$ and $T$ through $r$ by (11). First improve $T$ up to $2r$ with $X,G_i$ held at that accuracy, and thereafter improve all together as required. Each improvement may be shortened at the cutoff. This proves the expansions without assuming that the graph admits a convergent fractional series.

Apply the same projection as in (13) through degree two for $Q=3$ and degree three for $Q\ge4$. In the row of order $j$ divisible by $Q$, (5), (7) give $1+\widehat X^{h_j}-2\widehat X^{h_j} U^j=0$ to the retained degrees. Hence
$$
                  Y^{h_j}=2U^j-1+O(y^3).                         \tag{15}
$$
In every row of order $m\equiv1\pmod Q$, (13) holds to the retained degrees since the extra terms just described have positive integer shifts.

Write $U=1+A y+B y^2+O(y^3)$. By (14) and the quadratic coefficient in (15),
$$
       -h_j L_2+\frac{h_j(h_j-1)}2=2jB+j(j-1)A^2,\qquad
                    B=\frac{\beta}{8}(\beta j+\beta+2r).          \tag{16}
$$
As $U$ is common to all rows, this permits only one distinct order divisible by $Q$. This proves the assertion at $Q=3$.

Suppose $Q\ge4$ and write $Y=1-y-L_2 y^2-L_3 y^3+O(y^4)$. By the cubic coefficient in (13) with error now $O(y^4)$,
$$
        L_3=(h_m-1)L_2-\frac{(h_m-1)(h_m-2)}6
                              +mB+\frac{m(m-1)}2 A^2 .           \tag{17}
$$
Subtract its value at $m=1$. With $h_m=m\beta-r$ and (14), (16) the result is
$$
                  0=\frac{\beta(m-1)}{24}
                            \left(\beta(3j-m-1)+2r\right).
$$
By hypothesis $m>1$. Hence $2r/\beta=m+1-3j$ is an integer strictly between 0 and 2. It must be 1, which would give $\beta=2h$, contrary to (1). This excludes the order $j$ and proves the theorem.

**What worked and what remains.** The physical boundary relation for $g_i$ gives two powers of improvement in the real boundary data. It keeps the selected fractional coefficients independent of the unknown higher derivatives of the wall. A row with $\beta j$ integral then determines the second coefficient of the common graph factor $U$, while two other rows give incompatible cubic equations. At $Q=3$ the power $3r$ is integral and this last comparison fails. At $Q=2$ already $2r$ is integral. The argument also leaves the two unmixed possibilities in the theorem, integer contacts, and contacts without a simple remote zero. It does not force an arbitrary rival arc to reach a contact of the excluded kind.

The [symbolic checks](check_mixed_fractional_orders.py) derive the quadratic and cubic comparisons and test the separation of the retained powers.
