# The first difference at a smooth wall has odd order

Use the planar sound-soft setting of [two more coefficients at a smooth wall](two-more-coefficients-at-a-smooth-wall.md), called the coefficient proof below. The two incident directions are fixed, distinct and possibly opposite. A common zero curve reaches $(0,b)$ on one determination, where $0$ is on a smooth **nonanalytic** wall with horizontal tangent, and $b$ is free in the conjugate fluid. The complexified column satisfies $V_{zw}=-pV$, $p=k^2/4$. By the [one-branch theorem](one-branch-at-a-smooth-wall.md) the arriving graph is unique there and $w=b+t(z)$ with $t(z)\sim\lambda z^N$, $N$ a positive integer.

Take four rows with distinct physical orders $h_i$, a basis of constant combinations of the two real and two imaginary parts of the total fields. Write $m_i$ for the order of $V_i(0,b+v)$ in $v$. With $e=Nm_i-h_i$ independent of $i$, define on the physical wall
$$
   q_i(z)=V_{i,z}(z,\bar z),\qquad
   K_i(z)=z^{-e}\frac{V_{i,z}(z,b+t(z))}{q_i(z)},\qquad
                  k_0=K_i(0)\ne0 .
$$
The constant is independent of $i$. All powers and quotients below are ordinary Taylor expansions along the wall in the coordinate $z$. The operator $D_z=z\,d/dz$ here uses differentiation along the wall divided by the velocity of $z$. In particular $D_z q_i/q_i$ has constant term $h_i-1$. We use logarithmic derivatives only as quotients, so no logarithm choices are needed.

**Theorem.** If the Taylor series of the four $K_i$ are not all identical, let $r$ be the first degree where their coefficients differ. Then
$$
                      r=2s+1,\qquad s\ge1.                         \tag{1}
$$
The degree $r$ coefficients are affine in the orders $h_i$ with nonzero slope. In particular the quadratic coefficients must be **equal**, strengthening the earlier affine restriction. A first discrepancy at degree four, six, or any other even degree is also impossible.

There is a further restriction which uses only finitely many coefficients for each proposed $r$. Put $d=r-1$ and for $i=2,3,4$ define
$$
 A_i(z)=\frac{K_i(z)-K_1(z)}{z(h_1-h_i)},\qquad
 L_i(z)=\frac{D_z q_1/q_1-D_z q_i/q_i}{h_1-h_i}.
$$
Each $L_i(0)=1$. There are common constants $a\ne0$ and $\theta\ne0$ with
$$
 \begin{aligned}
       A_i(z)&=a z^d+O(z^{d+1}),\\
       A_i(z)-\frac{L_i(z)}{L_2(z)}A_2(z)
           &=(h_i-h_2)\theta z^{d+s}+O(z^{d+s+1})
                                                  &&(i=3,4),\\
                  \theta^2&=-\frac{a^3}{p b k_0}.                 \tag{2}
 \end{aligned}
$$
For instance at $r=3$ one needs the quartic coefficients as well. The two differences in the second line of (2), divided by the respective order gaps, must give the **same** cubic coefficient, and its square is prescribed. All conclusions concern the fixed measured waves. They give necessary conditions on an arriving curve, without requiring a second arriving branch.

## 1. Finite expansions of the equations for the wall

We use the lower half-disk construction of Sections 1–2 of the coefficient proof. We describe in detail the higher orders needed here. The conjugate coordinate is $s_0=\psi(\xi)$, with $\psi'(0)=1$, $z_0(\xi)$ approximates the physical first coordinate on the diameter, $T_0(z)$ approximates $t(z)$, and $V_i^r$ is the polynomial-axis reference field in that proof. The superscript on this field denotes the reference, independently of the integer $r$. Take the approximation degrees as high as in that proof with the weight $L$ sufficiently large compared with all fixed orders to be used. Let
$$
 Q_i=V_{i,z}^r(z_0,s_0),\qquad
 K_i^0=z_0^{-e} V_{i,z}^r(z_0,b+T_0(z_0))/Q_i .
$$
To every fixed order under consideration these have Taylor series $q_i(z_0)$ and $K_i(z_0)$ by (3) of the coefficient proof. We use the same unknowns $\delta,\eta$, pair ball and normalized equations $M_i$ of (4)–(5) there. The actual data solve $M_i=0$ on the diameter. To force analytic continuation of the wall it suffices to form two equations from these by operations respecting restriction to the diameter, with left sides
$$
           \delta+k_0\eta+\text{error},\qquad
                         c_*\eta+\text{error},\quad c_*\ne0,       \tag{3}
$$
where both errors have small Lipschitz constant in weight $L$ and small base value. Indeed the contraction and gluing argument in Section 3 there gives the desired continuation, contradicting nonanalyticity.

Write $D=\xi\,d/d\xi$. Operators at a given order below will be bounded rational functions of $D$, meaning rational functions $H(X)$ bounded as $X\to\infty$. Interpret a simple fraction $1/(D+h)$ by
$$
            \mathcal T_h f(\xi)=\int_0^1 u^{h-1} f(u\xi)\,du .
$$
Complex $h$ is allowed. Use compositions for repeated poles and add the constant part. In weight $L+j$ for any fixed shift $j$, with the norm of Section 2 there, this integral has norm at most $1/(L+j+\Re h)$. Fubini gives the resolvent identity and hence the ordinary rational product rules by partial fractions. In particular
$$
   H(D)\xi^l=\xi^l H(D+l),\qquad
                  H(D)=H(\infty)\,\mathrm{Id}+O(1/L)              \tag{4}
$$
as operators in these weights, the first formula denoting composition with multiplication. No positive powers of the differentiation operator are needed in the estimates.

Here is the finite expansion we will use. For any fixed positive $J_0$ we may write
$$
       M_i=\delta+K_i^0\eta+
          \sum_{l=1}^{J_0} \xi^l R_{il}(D)\eta+\text{remainder},   \tag{5}
$$
where $R_{il}(X)=O(1/X)$ at infinity are rational. On the pair ball the remainder has Lipschitz constant and base norm **tending to zero with the radius** in weight $L+J_0$, for each sufficiently large fixed $L$. Also $K_i^0$ may be replaced by its polynomial through degree $J_0$ with the same convention. Taylor coefficients used to any fixed order are independent of $L$ for large $L$. We take $J_0$ as large as necessary, for example $4r+4$.

To check (5), in the linear terms of (5) of the coefficient proof put $I_0 B=\int_0^\xi B(u)z_0'(u)\,du$ and introduce the two operators
$$
       H_v=\sum_{l\ge1}\frac{(-p v)^l}{l!} I_0^l,\qquad
                v=T_0(z_0)\ \text{or}\ v=s_0-b .
$$
The multiplier is outside the integration. Up to the indicated remainder, the remote equation for the unknown axis correction $B_i$ and the physical equation are
$$
       (1+H_{T_0(z_0)})B_i=Q_i K_i^0\eta,\qquad
       M_i=\delta+Q_i^{-1}(1+H_{s_0-b})B_i .                     \tag{6}
$$
Indeed the physical trace variation in $Z=z_0+\delta$ is $Q_i\delta$. The remote variation in $\delta$ vanishes to high order by the approximate root. The variation in $\eta$ gives $Q_i K_i^0\eta$ on the right as in (9) of the coefficient proof. All quadratic errors there have weight at least $2L-2|e|-\max h_i-2$. In the integrals, changing $Z'$ to $z_0'$ changes a factor by at most $L|\xi|^{L-1}$ times the pair norm. The input $B_i/Q_i$ is already bounded and Lipschitz in weight $L$, so this also gives arbitrarily many extra fixed powers as $L$ increases. The same applies to replacing $T$ by $T_0(z_0)$. These estimates use only the first derivative, since differentiation of the integral evaluates its integrand. The omitted base terms have arbitrarily high order by the chosen polynomial degrees. This proves (6) to the required accuracy on the whole ball.

Expand the inverse in (6) by a geometric series, keeping total integration count at most $J_0$. The rest gains at least $J_0+1$ powers by (8) of the coefficient proof, after cancelling the weight shifts of $Q_i$ and $1/Q_i$. Taylor expand the multipliers, first taking out the power $\xi^{h_i-1}$ from $Q_i$. Use $I_0=\xi\mathcal T_1 z_0'$ with the last factor acting by multiplication. The rules (4) now prove (5), with at least one rational factor of order $1/X$ for every integration. In particular all errors above have the stated small norms after shrinking the radius.

## 2. Removing the integrated terms in a difference of two rows

The coefficient proof gives $r\ge2$. Reorder the basis so the coefficients of degree $r$ for rows 1 and 2 differ. Form
$$
        U_i=\frac{M_i-M_1}{\xi(h_1-h_i)},\qquad
        A_i^0=\frac{K_i^0-K_1^0}{\xi(h_1-h_i)},\quad i=2,3,4 .
$$
Thus $A_i^0=(z_0/\xi)A_i(z_0)$ to the working order. The notation $A_i^0$ here refers to this quotient only. By (5), to any needed order
$$
       U_i=A_i^0\eta+\sum_{l\ge0}\xi^l S_{il}(D)\eta
                                     +\text{remainder}.           \tag{7}
$$
Every series of operators in what follows is truncated, and equality through a degree means equality of its coefficients with rational functions on the right of the powers. In particular
$$
    S_{i0}(X)=\frac{c}{(X+h_i)(X+h_1)},\qquad c=p b k_0\ne0.       \tag{8}
$$
This follows from the first integral in (7) of the coefficient proof. The constant $b$ is nonzero since the second coordinate is free.

For $0\le l\le d$ we need two facts about $S_{il}$. First $S_{il}(X)=O(1/X^2)$. Second, writing $[\xi^l]$ for coefficient extraction,
$$
 \lim_{X\to\infty} X^2 S_{il}(X)
   =[\xi^l]\left(
        p(b+T_0(z_0)-s_0)z_0' K_1^0
            \frac{D Q_1/Q_1-D Q_i/Q_i}{h_1-h_i}\right).          \tag{9}
$$
To prove both facts, expand (6) in the number of integrations. For one integration the normalized term before taking row differences is
$$
        p(b+T_0(z_0)-s_0)\,Q_i^{-1} I_0(Q_i K_i^0\eta).
$$
On a formal power $\eta=\xi^X$ the integral divided by $Q_i\xi^{X+1}$ has expansion, coefficient by coefficient in $\xi$,
$$
        \frac{z_0' K_i^0}{X}
       -\frac{(1+D)(z_0' K_i^0)+(z_0' K_i^0)D Q_i/Q_i}{X^2}
       +O(X^{-3}).
$$
Indeed integrate each monomial, expanding $1/(X+1+j)$ for its degree $j$. Up to degree $d$ the $K_i^0$ are identical. In a double integration the coefficient at $1/X^2$ is simply the product of the multipliers with $(z_0')^2$ after removing the two powers of $\xi$. The $Q_i$ factors cancel at this order, so its contribution to the difference is zero in the indicated range. More integrations cost $O(X^{-3})$. This proves (9), including the sign.

For $i=3,4$ construct a finite operator
$$
       P_i=\sum_{j=0}^d \xi^j P_{ij}(D)
$$
which takes the integral part of row 2 in (7) to that of row $i$ through degree $d$. Explicitly use the recursion
$$
  P_{il}(X)=
    \frac{ S_{il}(X)-\sum_{j<l} P_{ij}(X+l-j)S_{2,l-j}(X) }
         {S_{20}(X)} .                                            \tag{10}
$$
All coefficients are bounded rational functions by (8)–(9). In particular $P_{i0}(X)=(X+h_2)/(X+h_i)$. Taking limits at infinity in (10) amounts to ordinary series division in (9), giving
$$
      \sum_{j=0}^d \xi^j P_{ij}(\infty)
               =\frac{L_i(z_0)}{L_2(z_0)}+O(\xi^{d+1}).           \tag{11}
$$
Indeed the common factor in (9) is a unit and the logarithmic derivatives for $Q_i$ introduce just the common factor $\xi z_0'/z_0$ in passing to those for $q_i$.

Write $a_i=[z^d]A_i$ with $a_2\ne0$. Then
$$
        W_i=\xi^{-d}(U_i-P_i U_2)
           =\sum_{j\ge0}\xi^j B_{ij}(D)\eta+\text{remainder},
 \qquad B_{i0}(X)=a_i-a_2\frac{X+d+h_2}{X+d+h_i}.                  \tag{12}
$$
No negative powers remain by (10). If $a_i\ne a_2$, use $W_i$ for the second equation of (3), since the constant at infinity in (12) is nonzero. This would prove analyticity. Hence $a_i=a_2=a$ for both $i$. This proves the affine assertion and $a\ne0$. We now have
$$
   B_{i0}(X)=\frac{a(h_i-h_2)}{X+d+h_i},\qquad
   \sum_{j=0}^d \xi^j B_{ij}(\infty)
     =\frac{z_0}{\xi^{d+1}}\left(A_i(z_0)
             -\frac{L_i(z_0)}{L_2(z_0)} A_2(z_0)\right)
                                        +O(\xi^{d+1}).             \tag{13}
$$
All integrated terms in (7) vanish at infinity even in higher degrees by (5). Thus (11) suffices for the last equality, since $A_2$ starts in degree $d$.

## 3. A second elimination and parity

Take $W=W_3$ or $W_4$, or any constant linear combination of them for which the first coefficient $B_0$ in (12) satisfies
$$
                     B_0(X)=H/X+O(X^{-2}),\qquad H\ne0 .
$$
Write $B_j$ for the other coefficients of $W$. Let $s$ be the first positive index up to $d$ with $B_s(\infty)=b_*\ne0$, and put $s=\infty$ if there is none. We show
$$
               d=2s,\qquad a+\frac{c b_*^2}{H^2}=0.               \tag{14}
$$

Write $F_l(D)$ for the coefficients of $U_2$ in (7), combining both parts. By (8)–(9),
$$
 \begin{aligned}
 F_0(X)&=c/X^2+O(X^{-3}),\\
 F_l(X)&=O(X^{-2})\quad (0<l<d),\qquad
 F_d(X)=a+O(X^{-2}).
 \end{aligned}
$$
Set $m=\min(d,2s)$. Remove the terms of degree below $m$ in $U_2$ by subtracting $\sum_{l<m}\xi^l C_l(D) W$, where
$$
      C_l(X)=\frac{F_l(X)-\sum_{j<l}C_j(X+l-j)B_{l-j}(X)}{B_0(X)}.
                                                                    \tag{15}
$$
Despite the denominator of order $1/X$, the resulting rational functions are bounded. Indeed $C_0(X)=c/(HX)+O(X^{-2})$. For $l<s$ the numerator is $O(X^{-2})$ by induction. If $s<m$ then $C_s(\infty)=-c b_*/H^2$, since only $C_0(X+s) B_s(X)$ in the sum can contribute at order $1/X$. For $s<l<m$ every product in the sum has at least one index below $s$, so the numerator is $O(1/X)$ and $C_l$ is bounded.

Now divide the resulting difference of equations by $\xi^m$. The coefficient of degree zero is a bounded rational function of $D$ whose limit at infinity equals
$$
          a\,\mathbf 1_{m=d}
             +\frac{c b_*^2}{H^2}\,\mathbf 1_{m=2s},               \tag{16}
$$
omitting the second term for $s=\infty$. Indeed only the pair $j=s$, $m-j=s$ can give a nonzero constant in the subtracted sum. A nonzero limit gives the second equation in (3). To detail the estimates throughout both eliminations, every multiplier actually applied to an equation is bounded by (4), on each of the finitely many shifted weights. All coefficients in (10) and (15) are fixed before taking $L$ large. Divisions by $\xi$ cost at most $1+d+m$ powers in total. The choice of $J_0$ in (5) leaves a remainder small in weight $L$, including the base value. Terms of positive degree become small by shrinking the radius. For a degree-zero rational coefficient its difference from its limit has norm $O(1/L)$. All operations commute with restriction to the diameter. Thus (3) really follows in each stated invertible case, by first choosing $L$ large and then the radius small.

Nonanalyticity forces (16) to vanish. Both summands when present are nonzero, so both must occur. This proves (14). In particular $d$ is even and positive, proving (1).

Finally apply (14) to each separate row in (13). The leading coefficient of the difference in (2) is unchanged by replacing $z$ by $z_0=\xi+O(\xi^2)$ and multiplying by $z_0/\xi$. With $H=a(h_i-h_2)$, its quotient by $h_i-h_2$ therefore has square $-a^3/c$. The signs agree for $i=3,4$. Otherwise one could take a constant combination of $W_3,W_4$ cancelling $b_*$ but leaving $H\ne0$, contradicting the required first index $s=d/2$ for that combination. This proves (2).

**What worked and what remains.** The first elimination compares the coefficients at all finite orders using only bounded integral operators. The second distinguishes the powers at which an algebraic term and two integrations can both survive. The [exact checks](check_first_wall_difference.py) test the shifted products, the sign in (9), and the cancellation in (16). If the series coincide to all orders, the proof never gets $a\ne0$. If (2) holds at an odd first difference, the final constant is zero. These possibilities and the existence of a contact of the specified type remain separate issues for two prescribed waves.
