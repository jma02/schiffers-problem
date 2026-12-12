# Two merging zero curves for three or more Helmholtz solutions

Consider the complexified planar Helmholtz equation in the two independent coordinates $z=x_1+i x_2$ and $W=x_1-i x_2$,
$$
                    U_{zW}=\tau U,\qquad \tau=-k^2/4\ne0.            \tag{1}
$$
Use a vector $U$ of at least three holomorphic solutions, independent over $\mathbb C$ as germs. The real and imaginary parts of the two physical total fields give **four** such solutions for any two distinct incident directions, including opposites, by [real independence](two-prescribed-annulus.md), Section 1. Complexify the four real functions separately. Their independence persists under continuation.

Suppose on one continued branch we have two zeros
$$
             U(z(t),t)=U(z(t),y(t))=0,\qquad y(t)\ne t.              \tag{2}
$$
We have translated the common limiting $W$-coordinate to zero. Here are the precise access assumptions.

* The parameter $t$ tends to zero along a piecewise smooth path off zero, with length from any point to the end at most $C|t|$ at that point.
* The functions $z(t),y(t)$ are holomorphic germs along the path, $z$ is nonconstant and bounded, and $y(t)\to0$. The identities (2) hold along the path.
* Along the lifted $z$-path the fields are available in the same fixed disk $|W|<\delta$ about zero, holomorphically in both variables on a neighborhood of each slice. Both zeros use this determination. No bound on the fields or on the length of the $z$-path is assumed.

**Theorem.** The functions $z(t),y(t)$ and $U(z(t),W)$ extend holomorphically to $t=0$, the last on a possibly smaller $W$-disk. Moreover $y'(0)=\omega$ is a root of unity different from one. If the order of $\omega$ is $q$, one can choose independent linear combinations whose limiting functions of $W$ have distinct positive orders all divisible by $q$. In particular at least one has order at least $4q$ in the two-wave problem.

Thus the fields have convergent expansions in fractional powers of $z-z(0)$ at this access. If $z'(0)\ne0$ the continuation is ordinary in $z$. The conclusion allows a finite branching order. The hypothesis on the parameter path holds, for example, on a ray in a sector where the first zero can be parametrized by $W$.

The [two distinct zero argument](../scratchpad2/two-free-tracks-force-continuation.md) solves for derivatives at ordinary endpoints. Its linear system can degenerate when two zeros meet. Here the first obstruction to continuation is a possible $t\log t$ term. At the fourth order of the zero identities, three independent solutions force its coefficient to vanish.

## 1. Removing derivatives of the possibly singular coordinate

We allow a local coordinate $W=\psi(w)$ with $\psi(0)=0,\ \psi'(0)=1$. Initially $\psi(w)=w$. Write $x=\psi^{-1}(t)$, $Y(x)=\psi^{-1}(y(t))$, and $Z(x)=\tau(z(t)-h)$ for any fixed constant $h$. These paths in $x$ still satisfy the length bound. Put
$$
 \begin{aligned}
 a(w)&=\psi'(w),\qquad
 F(x,w)=\partial_w U(z(t),\psi(w)),\\
 (J_x f)(w)&=a(w)\int_x^w f(s)\,ds .
 \end{aligned}
$$
Since $U(z(t),\psi(x))=0$, equations (1) and (2) become
$$
 F_x=Z'(x)J_xF,\qquad
 U(z(t),\psi(w))=\int_x^w F(x,s)\,ds,\qquad
                         \int_x^{Y(x)}F(x,w)\,dw=0.                 \tag{3}
$$
The derivative $F_x$ holds $w$ fixed. Work on a small closed $w$-disk with the supremum norm on continuous functions holomorphic in the interior. Base points $x$ lie in its inner half. The operators $J_x$ are bounded, holomorphic in $x$, with $J'_x f=-a f(x)$. Set $G=e^{-ZJ_x} F$. Differentiating the exponential series gives the exact integral equations
$$
 \begin{aligned}
 G(x,w)&=G_0(w)+\int_0^x B(Z(s),s,w)G(s,s)\,ds,\\
 B(v,s,w)&=v\int_0^1(e^{-\theta vJ_s}a)(w)\,d\theta,\qquad
 F(x,\cdot)=e^{Z(x)J_x}G(x,\cdot).                                 \tag{4}
 \end{aligned}
$$
Indeed the $Z'$ terms cancel. In the other terms evaluation at $s$ after $e^{\theta vJ_s}$ is just evaluation at $s$. The remaining differential equation for $G$ has bounded operator coefficient since $Z$ is bounded. Its evolution and inverse are bounded by exponentials of a constant times the path length. They have limits at zero by the integral equation, so $G_0$ exists and the limiting evolution is invertible. Integrals starting at zero in (4) follow the reversed terminal path.

The components of $G_0$ are linearly independent as functions of $w$. Otherwise that combination would vanish in $G$ and $F$ by (4), hence in $U$ by (3) on the continued germs, since $z$ is nonconstant. By elimination choose a basis so that the primitives of the components of $G_0$ have the following expansions with distinct orders $n$.
$$
             g_n(w)=\int_0^w G_{0,n}(s)\,ds
                     =w^n+b_n w^{n+1}+c_n w^{n+2}+\cdots.           \tag{5}
$$

We record estimates justifying expansions throughout the proof. For a terminal point $x$, scale the path by $s=x\sigma$ and the disk variable by $w=x\eta$. The path from zero to $1$ in $\sigma$ has length at most $C$ and stays in $|\sigma|\le C$. Work in a fixed larger $\eta$-disk. Divide $G_n,F_n$ by $x^{n-1}$. Then the initial function is $g'_n(x\eta)/x^{n-1}$, the operator $J_{x\sigma}$ in scaled coordinates is $x a(x\eta)\int_\sigma^\eta$, and the integral term in (4) gains a factor $x$. For $Z$ in any fixed bounded ball in supremum norm, (4) gives uniformly convergent series by iteration, the ordered path integrals supplying factorial denominators. The expansions are uniform in the scaled paths. More explicitly one can hold the path and the values $Z(x\sigma)$ fixed and expand in the scale parameter replacing $x$ in all explicit factors. The resulting functions are bounded on a common small disk of scale parameters, also with a uniform Lipschitz bound in these values of $Z$, by the exponential series and iteration. Cauchy's estimates give the same bounds for Taylor remainders after division by the next power of the scale. This argument does not differentiate $Z$.

For bounded $v$ it follows that
$$
          \frac1{x^n}\int_x^{xv}F_n(x,w)\,dw=v^n-1+O(|x|).          \tag{6}
$$
The variant with scale $\max(|x|,|Y|)$ gives leading term $(Y^n-x^n)/\max(|x|,|Y|)^n$ and error $O(\max(|x|,|Y|))$. In particular $|Y/x|\to1$. Equation (6) now places the ratio near the finite set of common $n$-th roots of unity. It tends to one fixed root $\omega$ by continuity. The root $v=1$ is exact and simple and is the only root near one, by (6) on a small circle, so $\omega\ne1$. These facts are unchanged by a change of $\psi$ tangent to the identity. Write
$$
                         Y=\omega x(1+D(x)),\qquad D=O(|x|).
$$
For any one order $n$, (6) with left side zero determines this small $D$ uniquely. Its scaled expansion has the same uniform remainder and Lipschitz properties, by the simple-root contour formula.

## 2. The first two orders determine the type of expansion

Let $D_n$ be the small root just obtained from component $n$ alone. Define
$$
 \mathcal I_n Z=x^{-n}\int_0^x s^{n-1} Z(s)\,ds,\qquad
 \mathcal L_n Z=\mathcal I_n Z-\frac{Z(x)}{n+1}.
$$
From (4) the first correction to $g'_n(w)$ in $F_n$, for $w=O(x)$, is
$$
               Z(x)(w^n-x^n)+n\int_0^x s^{n-1}Z(s)\,ds
$$
up to $O(|x|^{n+1})$. The first term comes from $e^{ZJ_x}$ and the second from the first integral in $G$. Integration from $x$ to $\omega x$ gives
$$
       D_n=-(\omega-1)x\left(\frac{b_n}{n}+\mathcal L_n Z\right)
                     +O(|x|^2).                                     \tag{7}
$$
The remainder divided by $x^2$ is uniformly Lipschitz in the supremum of $Z$ along the terminal path by Section 1. For two orders $n\ne m$ use $D_n=D_m$ to get an exact equation
$$
 \mathcal M Z=\frac{b_m}{m}-\frac{b_n}{n}+\mathcal R[Z],
 \qquad \mathcal M=\mathcal L_n-\mathcal L_m,\qquad
 \begin{cases}
 |(\mathcal R[Z])(x)|\le C|x|,\\
 |(\mathcal R[Z])(x)-(\mathcal R[\widetilde Z])(x)|
       \le C|x|\sup_{0\leadsto x}|Z-\widetilde Z|.
 \end{cases}                                                       \tag{8}
$$
Here $\mathcal R$ is defined by the two remainders in (7) and the path notation denotes the terminal portion. The same equations define operators on bounded analytic inputs on a disk, integrating on radial segments. For analytic inputs the integrals do not depend on the path inside that disk, by (4).

For clarity we give the inversion details for (8). Write $E=x\,d/dx$, $\lambda=n+m+1$, $C_*=(n-m)/((n+1)(m+1))$. On bounded inputs,
$$
 \mathcal M=C_*\,\frac{(E-1)(E+\lambda)}{(E+n)(E+m)}.                \tag{9}
$$
In the denominator the inverses are $\mathcal I_n,\mathcal I_m$ with bounded initial condition. Indeed $(E+n)\mathcal I_n=1$ and direct subtraction gives (9). If $\mathcal M Z=f$, a particular inverse is
$$
       \frac1{C_*}\left[f+
        \frac{(n+1)(m+1)}{\lambda+1}
                     \big(\mathcal I_{-1} f-\mathcal I_\lambda f\big)
                  \right],                                         \tag{10}
$$
where $\mathcal I_{-1}f=x\int^x s^{-2}f(s)\,ds$ uses any fixed reference point when the integral from zero diverges. Formula (10) follows by partial fractions. More precisely apply $(E+n)(E+m)$ to the equation, then use (9) to solve the resulting differential equation. The homogeneous terms are multiples of $x$ and $x^{-\lambda}$. For bounded solutions and bounded $f$ the latter is excluded. Conversely a bounded solution of that differential equation solves (8) with right side $f$, since the error is a combination of $x^{-n},x^{-m}$ and is bounded. The formulas apply on the path by local holomorphy away from zero.

Along this path a continuous logarithm has $|\log x|=O(1+|\log|x||)$. Indeed remaining arclength is comparable to the modulus, so integrating $|ds|/|s|$ costs at most a constant per dyadic interval of remaining length. Thus a constant plus $O(|x|)$ on the right of (8) gives, by (10),
$$
                      Z=Z_*+O(|x|(1+|\log|x||)).
$$
In particular the first projection has a finite limit. **From now on choose the previously arbitrary center $h$ to be that limit of $z$**, so that $Z(0)=0$. Then $G_0=F(0,\cdot)$ in the sense of the limit given by (4). Choose the coordinate $\psi$ so one primitive in (5) becomes exactly $w^{n_0}$, using its analytic $n_0$-th root tangent to the identity and inverting. Under this coordinate change the limiting primitives are composed with $\psi$ by the chain rule. Their distinct leading orders remain the same. We now use (7) in these coordinates. It gives $b_n/n=b_{n_0}/n_0=0$ for every component.

Here are details on how many terms (8) supplies before any convergence is asserted. Put $\ell=\log x$. We obtain
$$
 \begin{aligned}
 Z(x)={}&x(L\ell+K)+x^2(P\ell+Q)
               +x^3(T\ell^2+U_3\ell+V)+o(|x|^3),\\
 D(x)={}&d x^2+x^3 D_3(\ell)+x^4 D_4(\ell)+o(|x|^4),              \tag{11}
 \end{aligned}
$$
where $D_3,D_4$ are polynomials of degrees at most one and two. To see this, $\mathcal R[0]$ is analytic with zero constant term. From (8) its difference from $\mathcal R[Z]$ is $O(|x|^2(1+|\ell|))$. Formula (10) integrates a term proportional to $x$ into a possible $x\ell$ term and a multiple of $x$. On remainders $O(|x|^j(1+|\ell|)^l)$ with $j>1$ both integrals taken from zero preserve the bound, by the arclength comparison. The multiple of $x$ is fixed once the first-order expansion has been taken.

Substitute this first approximation into (8), and then the approximation through order two. At each step the Lipschitz bound raises the error order by one. In (4) the operations on a finite expansion are products, convergent operator exponentials and integrations of powers times log polynomials. Equivalently expand in the scale as in Section 1. Each occurrence of $Z$ in a scaled term carries at least one explicit power of the scale before division by $x$ in (8). The resulting log degrees for $\mathcal R$ through orders one, two and three are therefore at most zero, one and two. Integrating a term $x^j$ times a log polynomial in (10) for $j>1$ does not increase its log degree. All omitted terms are bounded by the next power times a fixed power of $1+|\ell|$, using the scaled estimates and arclength comparison. This proves the first line. The same expansion of (7) gives the second, since $\mathcal L_n x=0$ and $\mathcal L_n(x\ell)=-x/(n+1)^2$. These expansions also justify formal coefficient computations with the differential equation in (3). One substitutes the finite log polynomials into (4), for which coefficientwise differentiation gives (3). No differentiation of an asymptotic remainder is required.

## 3. A logarithm is incompatible with three independent solutions

Write $a(w)=1+A w+B w^2+\cdots$ and $X_n=(n+1)(n+3)$. Compare the coefficients of $x^{n+2}$ in (3) for each component. Equivalently use (7) and $\mathcal R$ expanded at zero. The result is
$$
            nd+(\omega^2-1)c_n-\frac{n(\omega-1)L}{(n+1)^2}=0.       \tag{12}
$$
Indeed the $c_n$ term comes from $g_n(Y)-g_n(x)$ and the only other term at this order is the linear correction with $Z=x(L\ell+K)$, since $b_n=0$. If $\omega=-1$, two different $n$ already imply $L=0$.

Suppose $\omega\ne-1$. At order $x^{n+4}\ell^2$, (3) gives
$$
            [\ell^2]D_4-\frac{2(\omega-1)T}{X_n}=0 .
$$
The quadratic contribution with two leading factors of $Z$ has zero coefficient at this log degree, as checked below. Two orders give $T=0$. At order $x^{n+4}\ell$, use (12) and set $d_{41}=[\ell]D_4$. After division by $n(\omega-1)$ we obtain
$$
 \frac{d_{41}}{\omega-1}
 +\frac{-2U_3+2BL(\omega^2+\omega+1)/3+2\omega Ld/(\omega-1)}{X_n}
 -\frac{(\omega+1)L^2}{2X_n(X_n+1)}=0 .                              \tag{13}
$$
Multiplying by $X_n(X_n+1)$ gives a polynomial of degree at most two in $X_n$. The three distinct leading orders give three distinct roots. Evaluating the polynomial at $X_n=-1$ now gives $L=0$.

Here are the coefficient details. Start with $F^{[0]}=g'_n$, form $Y^{[j]}(x,w)=\int_x^w F^{[j]}(x,s)\,ds$, and iterate
$$
       F^{[j+1]}(x,w)=a(w)\int_0^x Z'(s)Y^{[j]}(s,w)\,ds.
$$
For this computation use the displayed polynomial-logarithmic part of (11), as justified above. Each step increases the offset by at least two. Evaluate the resulting $Y^{[j]}$ at the second endpoint. Step zero supplies $nd_{41}$ at offset four and log degree one. In step one, a term $Z=x^i$ with multiplier $w^{j-1}$ in $a$ and initial primitive $w^n$ gives at $w=\omega x$ the coefficient
$$
             (\omega^j-1)\left(\frac1{n+j}-\frac{i}{j(n+i)}\right)
$$
at offset $i+j$. Differentiate in $i$ to insert logarithms. For $i+j=4$ the middle case $i=j=2$ contributes no log. With $T=0$ the terms from $i=3,1$ give
$$
           \frac{-2n(\omega-1)}{X_n}
                 \big(U_3-BL(\omega^2+\omega+1)/3\big).
$$
The initial correction $c_n w^{n+2}$ and the displacement $\omega d x^3$ of the endpoint give, respectively,
$$
             \frac{L c_n\omega(\omega^2-1)}{n+3},\qquad
             \frac{L\omega n d}{n+1}.
$$
No other term of the displacement can enter this log coefficient.

In step two only $a=1$, $Z=x(L\ell+K)$ and $g_n=w^n$ are needed. The integrand for the log-squared term after scaling, apart from $L^2$, is
$$
             \frac{s w^{n+1}-w s^{n+1}}{n+1},
            \qquad 0\le s\le1,\quad 1\leadsto\omega\text{ in }w.
$$
Its integral is zero since $\omega^n=1$. Hence also the mixed $LK$ term at log degree one is zero. For the coefficient of $L^2\ell$, multiply this integrand by $2\log s+1$ and subtract $n s^{n+1}(w-s)/(n+1)^2$. This follows by integrating $t^n(\log t+1)$ once. Integrating in $w$ and $s$ gives
$$
 -\frac{(\omega^2-1)n}{2(n+1)(n+2)^2}
 -\frac{n}{(n+1)^2}\left(\frac{\omega^2-1}{2(n+2)}
                                      -\frac{\omega-1}{n+3}\right).
$$
The same coefficient follows on any allowed path by evaluation of the power-log primitives, using the continued logarithm of $x$. Combining these terms and substituting (12) gives (13). The [symbolic calculation](check_merging_curves.py) checks the recurrence with variable $n$.

## 4. Convergence and the possible branching

We have $Z=Kx+O(|x|^2(1+|\ell|))$. In fact $Z-Kx=O(|x|^2)$. By (8), replacing $Z$ by zero in $\mathcal R$ costs $O(|x|^2)$ now. The coefficient of $x$ in $\mathcal R[0]$ must vanish since otherwise (10) produces $L\ne0$. Apply (10) with both integrals from zero to the resulting $O(|x|^2)$ right side, keeping the fixed homogeneous term $Kx$.

Denote this inverse with both lower endpoints zero by $\mathcal B$. It is bounded for the norm $\sup|f(x)|/|x|^2$ on a small disk and also on a terminal path. On the disk use radial integration. On the path use comparability with remaining length, as in Section 2. The equation
$$
                         Z=Kx+\mathcal B\mathcal R[Z]                \tag{14}
$$
is a contraction on a sufficiently large fixed ball about $Kx$ in this weighted norm on a sufficiently small disk of analytic functions. Indeed $\mathcal R[Kx]=O(|x|^2)$, and the second bound of (8) gives a Lipschitz constant $O(\text{radius})$ after application of $\mathcal B$. The analytic solution restricts to a solution on the terminal path by path independence in the disk. There it must coincide with the given one. For their difference the same norm estimate holds, using $\sup_{0\leadsto x}|s|\le C|x|$ on the path, so the difference norm is zero after shortening the path. Equality as germs follows by the identity theorem.

Equations (4), (3) now extend the fields in the parameter and in $w$. The simple root of (6) extends $Y/x$ analytically with value $\omega$. Returning to the original coordinates preserves that multiplier. The primitives (5) with $Z(0)=0$ are precisely the limiting field components, giving the order assertion. A holomorphic local change of parameter writes the nonconstant first coordinate as its limit plus a positive integer power of that parameter. This proves the fractional-power assertion. $\square$

**A local example showing the limitation.** Take $z=t^4$ and the two zeros $W=t,-t$. Put $s=t^2$. For any positive integer $j$ solve
$$
 \partial_W Q_j(s,W)=2\tau s\int_{W^2}^s Q_j(v,W)\,dv,\qquad
                          Q_j(s,0)=j s^{j-1}
$$
and set $U_j=\int_{W^2}^s Q_j(v,W)\,dv$. This analytic solution exists on small disks by iteration in $W$ with bounded primitive operator in $s$, choosing $|W|^2$ smaller than the $s$-radius. Then $\partial_s\partial_W U_j=2\tau s U_j$, so on a branch of $s=\sqrt z$ the original equation (1) holds. Both zeros are exact and $U_j(z,0)=s^j$, giving any desired number of independent solutions. Odd $j$ really do branch in $z$. These are local complex solutions, with no incident wave or radiation condition imposed.

**What worked and what remains.** An equation from two orders leaves the homogeneous term $Kx$ and a possible logarithm. The third distinct leading order supplies the extra equation that removes the logarithm. This treats a meeting in a common free coordinate disk, even if the other coordinate has no assumed limit. It does not prove that two physical walls supply such a meeting, or that every continuation path satisfies the length bound. The example shows why a proof of ordinary continuation in the first coordinate would require more information.
