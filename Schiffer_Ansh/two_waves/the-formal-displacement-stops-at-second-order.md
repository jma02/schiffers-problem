# A first variation forced at a nonanalytic contact cannot extend to second order

Take the setting and notation of the [all-order test](every-order-at-an-isolated-nonanalytic-contact.md) for two prescribed waves in the plane. This note proves a formal obstruction. The distinction between an infinitesimal displacement and a family of actual zero curves matters here.

Write $V$ for the four real quadratures complexified on a fixed determination, with $V_{zw}=-pV$. At the physical and arriving graphs
$$
      V(z,S(z))=V(z,B(z))=0,\quad
      V_z(z,S(z))=q(z),\quad V_z(z,B(z))=z^e A(z) .
$$
Use $S(0)=0$, $S'(0)=1$, $B(0)=b\ne0$, $B$ nonconstant, and distinct orders $h_i-1$ for the four entries of $q$. Put $D=z\,d/dz$ on the parameter. The preceding proof gives
$$
 \tau\sim\ell z^s,\qquad \ell\ne0,\quad s\ge1,\qquad
       \kappa(0)=k_0\ne0,\qquad c=pb k_0 .
$$
Use a formal symbol $E$ satisfying $D E= E/\tau$. This is an algebraic differentiation rule. We make no assertion about an actual exponential function. The formal inverse of $\partial_z$ on $E^j f$ at fixed $w$, $j=1,2$, is $E^j I_j f$, where
$$
     I_j=(1+\tau D/j)^{-1}(\tau z/j),\qquad
       T_{j,W}f=\sum_{l\ge0}\frac{(-pW)^l}{l!} I_j^l f,\qquad
       H_j=T_{j,B}T_{j,S}^{-1}.                                  \tag{1}
$$
Products within operators mean composition, and $\tau z/j$ acts by multiplication. The all-order test is precisely
$$
                             A=H_1(\kappa q).                     \tag{2}
$$

At order $j$ allow variations of the form $E^j V_j(z,w)$ solving the mixed equation, with
$$
                V_j(z,w)=\sum_{l\ge0}\frac{(-pw)^l}{l!} I_j^l g_j ,
                                                                     \tag{3}
$$
where $g_j$ is an arbitrary four-entry vector of formal Laurent series bounded below in degree. This is the response from the varying first-axis data, with no independent change of the opposite axis. It is exactly what one obtains by integrating the mixed equation in $z$ with the above inverse. The series can be evaluated at both graphs since each integration raises degree by $s+1$. In particular the two traces satisfy $V_j(z,B)=H_j V_j(z,S)$.

**Theorem.** Give the field and both zero traces a formal parameter $t$ as follows,
$$
 \begin{aligned}
   V^{[t]}(z,w)&=V(z,w)+t E(z)V_1(z,w)+t^2 E(z)^2 V_2(z,w),\\
      V^{[t]}(z+t E X_1+t^2E^2 X_2,S(z))&=0,\\
      V^{[t]}(z,B(z)+t E Y_1+t^2E^2Y_2)&=0 .                    \tag{4}
 \end{aligned}
$$
The graph coefficients $X_j,Y_j$ may be Laurent series. Fix
$$
                X_1=-\kappa,\qquad Y_1=z^{-e} B'.
$$
Then (4) holds through first order for a unique $V_1$ of the form (3). There are **no** $X_2,Y_2,V_2$ of the indicated form making (4) hold through second order.

The first-order assertion follows directly. The physical trace of $V_1$ must be $\kappa q$. The remote trace must be $A$ since $V_w(z,B)=-z^e A/B'$. Thus (2) is exactly the condition for existence, and the first trace fixes $g_1$ by (1).

## 1. Expansion of the two equations

Let $W_S=V_{1,w}(z,S)$ and $W_B=V_{1,w}(z,B)$. A prime means an ordinary derivative along the parameter, except when a partial derivative is explicitly indicated. At the two graphs $V_{zw}=0$, so
$$
     V_{zz}(z,S)=q',\qquad
     V_{ww}(z,B)=\frac1{B'}\left(-\frac{z^e A}{B'}\right)' .
$$
At the first graph the partial derivative at fixed $w$ of $E V_1$, divided by $E$, is $(\kappa q)'+\kappa q/(z\tau)-S'W_S$. Substitution in (4) gives, for two scalar series $\alpha,\beta$,
$$
 \begin{aligned}
 z V_2(z,S)&= q\alpha+\tfrac12\kappa^2 Dq-z\kappa S' W_S,\\
 z V_2(z,B)&= A\beta+z^{-e}\big(\tfrac12 D A-z B' W_B\big),\\
 \alpha&=-zX_2+\kappa D\kappa+\kappa^2/\tau,\\
 \beta&=z^{e+1}Y_2/B'+\tfrac12 z^{-e}(e-z B''/B').
 \end{aligned}                                                     \tag{5}
$$
These allow arbitrary $\alpha,\beta$ since the two multipliers of $X_2,Y_2$ are invertible Laurent series.

Since multiplication by $z$ need not commute with transfer, put $\widetilde H_2=z H_2 z^{-1}$. Define
$$
       R=z^{-e}\big(\tfrac12 D A-z B' W_B\big)
          -\widetilde H_2\big(\tfrac12\kappa^2 Dq-z\kappa S' W_S\big).
$$
The necessary condition is
$$
                         R=\widetilde H_2(q\alpha)-A\beta .       \tag{6}
$$

## 2. Coordinates in the four derivative columns

Denote coordinates in the basis $q,Dq,D^2q,D^3q$ by $[\,\cdot\,]_m$, starting at $m=0$. This is a basis over Laurent series. After division of each row by $q_i$ the matrix has invertible constant term by the Vandermonde formula. Thus $D^l q$ with $l\ge4$ has coordinates of nonnegative order. For $m=1,2,3$ put
$$
    P_m(Z)=[Z]_m-\frac{[A]_m}{[A]_0}[Z]_0 .
$$
These operations eliminate $\beta$ in (6). Let $\operatorname{ord}$ denote the first nonzero degree, infinite for zero.

For a nonzero Laurent series $f\sim f_* z^u$, the expansion of $H_j(qf)$ starts with $qf$, with terms involving integrations contributing to coordinate zero only at degrees at least $u+1+s$. For $m=1,2,3$,
$$
      [H_j(qf)]_m\sim (-1)^{m+1}p b\, f_*
                     (\ell/j)^{m+1}z^{u+1+(m+1)s}.                \tag{7}
$$
The same holds for $z H_j z^{-1}$. This is the computation of (8) in the [all-order proof](every-order-at-an-isolated-nonanalytic-contact.md#3-the-leading-coefficients-and-the-fourth-row). In more detail, in the expansion of (1), a term using $v\ge1$ integrations and leaving $m$ derivatives on $q$ raises degree by at least $v+(m+v)s$. The first term with $m$ derivatives comes from $-p(B-S)I_j$, taking all $m$ derivatives on $q$. The bound for $l\ge4$ derivatives increases strictly with $l$, so reducing those columns into the basis does not affect the stated leading terms. The same rule applies with $Dq$ as input, shifting the output column indices up one before reduction.

Thus $[A]_0=k_0+O(z)$ and $[A]_m$ has the leading term in (7) with $j=1$, $u=0$, $f_*=k_0$. If $\alpha\sim\alpha_* z^u$ then
$$
 P_m(\widetilde H_2(q\alpha))
     \sim (-1)^{m+1}p b\,\ell^{m+1}(2^{-m-1}-1)
                      \alpha_* z^{u+1+(m+1)s},\quad m=1,2,3 .     \tag{8}
$$
In particular its orders increase in steps of exactly $s$.

For clarity, the $w$ derivatives appearing in (5) contribute no leading term in the comparisons below. Before any reduction into the basis, each comes from the derivative of (3) with $g_1=T_{1,S}^{-1}(\kappa q)$. Every term has at least one integration, since the $l=0$ term vanishes on differentiation. Thus its coefficient of $D^m q$ has order at least $1+(m+1)s$ for $m\ge0$. Further transfer by $\widetilde H_2$ preserves the estimates by the same integration count. Both $S',B'$ have nonnegative order.

Let $v=\min(0,-e)$. We have $[R]_0=O(z^v)$, and
$$
 \begin{aligned}
    P_1(R)&=\tfrac12(z^{-e} k_0-k_0^2)+O(z^{v+1}),\\
    P_m(R)&=O(z^{v+1+ms})\qquad (m=2,3).
 \end{aligned}                                                     \tag{9}
$$
Indeed $D A$ has leading first coordinate $k_0$ in column $Dq$ by differentiating $[A]_0 q$, and the leading contribution in column $m=2,3$ is $[A]_{m-1}$ by differentiating $D^{m-1}q$. Terms with derivatives on the scalar coefficients stay at the higher orders. On the other side the shifted version of (7) applies to $\widetilde H_2(\kappa^2 Dq)$. The subtraction in $P_m$ has order at least $v+1+(m+1)s$.

If $e\ne0$ or $k_0\ne1$, $P_1(R)$ has order $v$. Then $\alpha$ cannot vanish and (8) forces $P_2(R)$ to have order $v+s$, contradicting (9).

## 3. The last possibility

Let $e=0$ and $k_0=1$, so $c=pb$. Keeping the actual coefficients at the orders in (9) gives
$$
 \begin{aligned}
    P_2(R)&=\tfrac12(1-2^{-2})c\ell^2 z^{1+2s}+O(z^{2+2s}),\\
    P_3(R)&=-\tfrac12(1-2^{-3})c\ell^3 z^{1+3s}+O(z^{2+3s}).
 \end{aligned}                                                     \tag{10}
$$
The terms $1$ arise from $D A$ and the powers of $1/2$ from the transfer on $Dq$ at the second power of $E$. This uses $s\ge1$. Neither coefficient is zero. Comparing with (8) at $m=2$ gives $u=-s$ and
$$
                 \tfrac78 \ell\alpha_*=\tfrac38 .
$$
At $m=3$ it gives
$$
                 \tfrac{15}{16}\ell\alpha_*=\tfrac7{16}.
$$
These require $\ell\alpha_*=3/7$ and $\ell\alpha_*=7/15$, respectively. This contradiction proves the theorem.

**What worked.** The obstruction uses three rows when $e\ne0$ or $k_0\ne1$, by the same proof in the first three derivative columns, and uses the fourth in the last case. The [checks](check_second_wall_displacement.py) compute the two graph expansions and the competing constants independently.

**What remains.** Equation (2) follows from nonanalyticity by a finite-order elimination at each degree. This only supplies the linearized solution. The new obstruction concerns the stronger demand (4) on a family with its pure $E^2$ correction and fixed opposite axis. It does not show that an actual single nonanalytic contact supplies such a family. In particular the calculation alone does not prove that the wall is analytic.
