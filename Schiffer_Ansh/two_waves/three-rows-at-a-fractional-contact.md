# Three rows at a fractional contact of a continued zero curve

Use the same planar sound-soft problem, two distinct prescribed plane waves, and a common zero graph reaching the wall at a simple remote zero as in [the mixed-order proof](excluding-mixed-fractional-orders.md), Section 1. This includes opposite directions. The graph has leading term $\lambda z^{P/Q}$ in its displacement from the free second coordinate, with $P/Q$ reduced. For each nontrivial constant complex combination $V_i$ of the four real fields, $m_i$ denotes the order of $V_i(0,b+v)$ in $v$ and $h_i$ its physical order in equation (2) of that proof.

**Theorem.** If $Q\ge4$, the four distinct attainable remote orders must be
$$
                         1,\qquad Q n_2,\qquad Q n_3,\qquad Q n_4
                         \quad(1\le n_2<n_3<n_4).                 \tag{1}
$$
In particular the first derivative and all derivatives through order $Q-1$ in the free coordinate at $(0,b)$ are complex multiples of the same nonzero column. The derivatives with orders strictly between each successive pair in (1) are in the span of the columns already reached.

Indeed, new independent derivative columns occur precisely at the attainable orders, by taking the annihilator of all preceding columns. The [fractional power test](fractional-contact-and-the-shape-of-the-wall.md) gives the two possible residues $0,1$ modulo $Q$, and the mixed-order proof excludes a mixture of the two residues above order 1. We exclude the possibility that all orders are $1$ modulo $Q$. The new argument needs only **three distinct** orders in this residue class.

## 1. Why the graph factor needs its own expansion

Suppose there are three such orders including 1. Retain the notation of (1)–(12) of the mixed-order proof, in particular
$$
 \beta=P/Q,\quad h=\min_i h_i,\quad r=\beta-h>1,\qquad
 h_i=\beta m_i-r,\quad c_i\lambda^{m_i}=h_i a_i D,\quad D\ne0
                                                                    \tag{2}
$$
for these three rows. The conformal wall parameter is $z=Z(x)=x X(x)$, $x$ real. The normalized graph factor is $T(x)=t(Z(x))/(\lambda Z(x)^\beta)$, and $G_i(x)=V_i(Z(x),0)/(a_i x^{h_i})$. The functions $X,T,G_i$ tend to 1. Powers of $x$ on the left carry phase $e^{i\pi\nu}$ for exponent $\nu$. Write $A_i(z)=V_i(z,b)$ and $g_i(z)=V_i(z,0)$.

The earlier proof used a row with $\beta m_i$ integral to find $T$. Without that row, dividing an ordinary Taylor term by $x^r$ can introduce a power $n-r$ with $n$ a positive integer. In particular, dropping all these terms before comparing coefficients at $3r$ would be unjustified. We first locate the earliest effect of two such terms multiplied together.

Here is the equation for each row on the physical edge. Let $f_i(v)=V_i(0,b+v)$, $I_v$ the primitive from $v=0$, and $I_0$ the first-coordinate primitive from zero. The function $B_i$ in (5) of the mixed-order proof is analytic at zero and starts with $-a_i z^{h_i}$ by (2) and (8) there. Set
$$
 \begin{aligned}
    W_i&=\frac1{a_i x^{h_i}}\sum_{n\ge1}
                    \frac{(-p b)^n}{n!} I_0^n g_i(z),\\
    R_i&=\frac{1}{h_i a_i x^{h_i}}\left(
       f_i(t)-c_i t^{m_i}+\sum_{n\ge1}\frac{(-p)^n}{n!}
        \left(t^n I_0^n A_i(z)+z^n (I_v^n f_i)(t)\right)\right),
 \end{aligned}
$$
where $p=k^2/4$ and $t=t(Z(x))$. Equations (5), (7) there give
$$
 0=\frac1{h_i}\left(G_i+\frac{B_i(xX)}{a_i x^{h_i}}+W_i\right)
                      +D x^r X^{\beta m_i} T^{m_i}+R_i .           \tag{3}
$$
The derivative of the $B_i$ term including its prefactor in $X$ tends to $-1$. In the term with $D$ the derivative in $T$ divided by $x^r$ tends to $D m_i$. These two distinct columns allow us to solve for the next coefficient of $X$ and of $x^r T$ simultaneously.

## 2. Which powers occur

Set
$$
 \Lambda=\{n+jr:n,j\in\mathbb Z_{\ge0},\ n+jr\le3r\}.
$$
The representation is unique since $Q\ge4$. We claim that $X,G_i$ and $x^r T$ have expansions through $3r$ supported in $\Lambda$, and
$$
     [x^{n-r}]T=0\quad\text{whenever}\quad 0<n-r<r,\quad n\in\mathbb Z.
                                                                    \tag{4}
$$
As before, an expansion through $s$ has remainder $o(|x|^s)$. For each complex row include its nonzero real and imaginary parts in the boundary calculation. These parts require no hypothesis on their remote orders. They use only $X$ and their physical data in (6) of the mixed-order proof.

Section 2 of that proof gives the claim about the expansions through $r$, with $[x^r]X=D$ and $T=1+o(1)$. Proceed in steps of $1/Q$ up to $3r$. At a step $e>r$ suppose all earlier powers are in $\Lambda$ for $X,G_i,x^r T$. Thus exponents of $T$ obtained so far are either in $\Lambda$ or of the form $n-r>0$ with $n$ integral. If a nonzero coefficient of this latter type has occurred with $n-r<r$, denote the first such exponent by $d_0$. In this event we carry the induction only up to
$$
                   e_0=r+2d_0=2n-r<3r.                          \tag{5}
$$
This stopping instruction is unambiguous since $d_0$ is found at the strictly earlier step $r+d_0$. We will show that reaching $e_0$ is impossible. Otherwise the induction goes up to $3r$.

At step $e$ the $G_i$ are known through $e$ by the real boundary argument of Section 2 of the mixed-order proof, which gains a full power from the preceding step. That argument uses only products of known powers in $X,G_i$ with additional positive integer shifts, so the new exponents stay in $\Lambda$. The same holds for $W_i$ by integration. In particular neither has a coefficient at a positive pure multiple of $r$ up to $3r$. Ordinary compositions of $X$ with an analytic function at 1 preserve $\Lambda$. The normalized $A_i(z)/x^{h_i}$ in the primitives is known at preceding orders by (5) of that proof. It starts at order $r$.

For $R_i$, write $t=\lambda x^{r+h} X^\beta T$. Terms from $f_i$ above order $m_i$ have prefactors $x^{r+j\beta}$ with $j\ge1$ after normalization, and those from $z^n (I_v^n f_i)(t)$ have prefactors $x^{r+j\beta+n}$ with $j\ge n\ge1$. The primitive $I_0^n A_i$ divided by $x^{h_i}$ starts at $r+n$ and multiplies $t^n$. Consequently all terms in $R_i$ use preceding coefficients only. At least one positive integer shift is present in addition to the leading $r$, since $\beta=r+h$. More explicitly, terms with $T$ can be expanded as $x^r T^{m_i}$ times factors of $t$ and ordinary powers of $x,X$ in the first two cases, and as powers of $t$ times the normalized primitives in the third case. Each $t$ by itself has only exponents in $\Lambda$ with a positive integer shift from $h$. The following product observation thus covers all three cases.

In $x^r T^m$ a single factor of type $n-r$ combines with the initial $r$ to give the positive integer $n$. If there are at least two such factors their earliest possible contribution is at (5) or, when no $d_0$ has occurred, strictly above $3r$. At $e_0$ the only contribution of this kind uses exactly two factors of exponent $d_0$ and constants in the remaining factors. It cannot enter $R_i$ because of the extra shifts. All the finite expansions used here follow by Taylor expansion at 1 and the integration rule of the mixed-order proof. Higher terms of the primitive sums are bounded by the corresponding powers from their lengths, so only finitely many terms enter.

We give details of the actual coefficient solve. Insert the expansions through $e-1/Q$ of $X,x^r T$ as trial values in the $B_i$ and $D$ terms of (3), retaining the just computed $G_i,W_i,R_i$. The residuals have the form $b_i x^e+o(|x|^e)$ since all lower coefficients have been satisfied and all powers lie in the grid $Q^{-1}\mathbb Z$. Subtract these equations from the exact ones. For the two unknown differences in $X,x^r T$ the resulting coefficient matrix has rows tending to
$$
                                (-1,D m_i).                       \tag{6}
$$
Indeed use the integral of the derivatives on the line segment between the trial and actual values in $(X,T)$, dividing the second column by $x^r$. For $G_i,W_i,R_i$ the expansions were of the actual functions, so no differentiation of those expressions is used. Any two rows in (6) are independent. Thus the differences equal fixed multiples of $x^e$ plus $o(|x|^e)$, and all three equations hold for those coefficients. This proves the induction step, with zero coefficients at $e\notin\Lambda$ before any stopping step by the product observation.

Now suppose we reach $e_0$. It is outside $\Lambda$. Indeed $e_0\equiv-r$ modulo 1 and $e_0<3r$, whereas the possible residues below $3r$ are $0,r,2r$, all different from $-r$ since $Q\ge4$. Thus the only residuals at this step are
$$
                     b_i=D\binom{m_i}{2}([x^{d_0}]T)^2 .
$$
They would have to be affine in $m_i$ by (6). A quadratic with nonzero quadratic coefficient cannot agree with an affine function at three distinct numbers. This excludes the stopping step. It proves (4) and the expansion claim.

## 3. Three cubic equations

Keep only the terms at $0,r,2r,3r$ in $X,G_i,x^r T$, writing $v$ for $x^r$. In $T$ keep terms at $0,r,2r$ and use the same variable. Use hats for these polynomials. By (4), a product using two terms $n-r$ from $T$ cannot contribute through $3r$ in $x^r T^{m_i}$. A product using just one has a positive integer shift. Consequently the retained part of $x^r T^{m_i}$ is exactly $v\widehat T^{m_i}$ modulo $v^4$. All other products in $\Lambda$ preserve this projection through the cutoff. The integer shifts proved above remove $W_i,R_i$ and all terms of $B_i$ beyond the leading one. We also have $\widehat G_i=1$.

As in (13) of the mixed-order proof, put $y=D v\widehat X^r$, $Y=1/\widehat X$, $U=\widehat T$, using the inverse change of formal variable at zero. Equation (3) gives
$$
                        Y^{h_i}=1-h_i y U^{m_i}+O(y^4).           \tag{7}
$$
Write $Y=1-y-L_2 y^2-L_3 y^3+O(y^4)$ and $U=1+A y+B y^2+O(y^3)$. Comparing quadratic coefficients for two distinct orders gives $A=-\beta/2$, $L_2=-(1+r)/2$. Comparing cubic coefficients gives
$$
        L_3=(h_i-1)L_2-\frac{(h_i-1)(h_i-2)}6
                                      +m_i B+\frac{m_i(m_i-1)}2 A^2 .
$$
By (2) the right side is a polynomial in $m_i$ with quadratic coefficient
$$
                        -\frac{\beta^2}6+\frac{\beta^2}8
                                  =-\frac{\beta^2}{24}\ne0 .
$$
It cannot equal $L_3$ for the three distinct orders. This proves the theorem.

**What worked and what remains.** Three equations determine whether the powers introduced by division by $x^r$ can interfere with the cubic terms. Their first possible interference is already inconsistent with those equations. The result leaves one order equal to 1 and the other three divisible by $Q$ when $Q\ge4$. It also leaves smaller denominators, integer powers and nonsimple remote zeros. It is a necessary local test for an exact two-wave match.

The [checks](check_three_fractional_rows.py) verify the two polynomial contradictions and enumerate the shifted powers for a range of rational exponents.
