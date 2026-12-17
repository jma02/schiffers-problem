# Every Taylor order at an isolated nonanalytic contact

Consider two distinct prescribed incident waves in the planar sound-soft problem, including opposite incidences. Use the setting of the [odd first-difference proof](first-difference-at-a-smooth-wall.md) and the [exclusion of agreement to every order](excluding-agreement-to-every-order.md). We work locally on a fixed determination. A common complex zero curve of the four real quadratures reaches $(0,b)$ with the wall smooth but nonanalytic at $0$, horizontal tangent and fluid above. The point $b$ is in the open conjugate fluid. Put $z=x_1+ix_2$, $w=x_1-ix_2$ and $p=k^2/4$. The complexified column $V$ satisfies $V_{zw}=-pV$. Write $S(z)$ for the physical wall series of $\bar z$ and $B(z)$ for the arriving graph series, so $S(0)=0$, $S'(0)=1$, $B(0)=b\ne0$. The graph expansions and all ratios below have their meaning from the cited proofs. No Taylor series is assumed convergent.

Choose a constant basis of four rows with distinct physical orders $h_i$ and write
$$
 q_i=V_{i,z}(z,S(z))\sim d_i z^{h_i-1},\qquad
 A_i=z^{-e}V_{i,z}(z,B(z)),\qquad K_i=A_i/q_i .
$$
Here $d_i\ne0$, $e$ is the integer common to all rows in the first-difference proof, and $K_i(0)=k_0\ne0$ is independent of $i$. We use $A_i$ here for a derivative, not for a divided difference. Put $q=(q_i)$, $A=(A_i)$, $D=z\,d/dz$, $c=pbk_0$. The earlier results give
$$
         K_i-K_1=(h_1-h_i)a z^{2s+1}+O(z^{2s+2})
                     \quad(i=2,3,4),\qquad a\ne0,\quad s\ge1.      \tag{1}
$$

**Theorem.** There is a scalar series $\tau=\ell z^s+O(z^{s+1})$ with $\ell^2=-a/c$ and a series $\kappa$ with $\kappa(0)=k_0$ such that, for all four rows simultaneously,
$$
             A_i=\sum_{j\ge0}\frac{(-p B(z))^j}{j!}
                              I_\tau^j g_i,\qquad
      \sum_{j\ge0}\frac{(-p S(z))^j}{j!} I_\tau^j g_i
                                   = q_i\kappa,\qquad
           I_\tau f=(1+\tau D)^{-1}(\tau z f).                   \tag{2}
$$
In these formulas the powers of $B,S$ multiply **after** the integrations. The inverse is by geometric expansion. It makes sense on Laurent series bounded below in degree, since $\tau D$ increases order by at least $s$. The $g_i$ are determined uniquely by the middle equation.

Given $S,B,q_i,K_1,K_2$, there are at most two possible lists $(K_3,K_4)$ to all orders. More precisely each choice of the square root $\ell$ determines all remaining coefficients in (2) successively. The third row distinguishes the two choices. In particular the fourth row cannot be chosen independently even at orders much higher than the first difference.

**Four-row test.** Put $\Delta=\det(q,Dq,D^2q,D^3q)$. Then
$$
       \boxed{\quad
       \frac{\det(q,Dq,D^2q,A)}{\Delta}
                    =\frac{a^2}{c} z^{4s+1}+O(z^{4s+2}).\quad}     \tag{3}
$$
The division is legitimate since factoring $q_i$ from each row gives a Vandermonde determinant at zero. For example a first difference of degree three forces a nonzero term of degree five in (3). All the statements are necessary conditions for a contact. They do not assume that a contact occurs for every matching pair.

## 1. Dividing the linearized equations to every finite order

We explain the passage from finite estimates to a formal identity. This is important because a formal solution of a singular equation need not define any actual boundary perturbation.

Use the lower half-disk coordinate $\xi$ and $D_\xi=\xi\,d/d\xi$ as in [Section 1 of the odd first-difference proof](first-difference-at-a-smooth-wall.md#1-finite-expansions-of-the-equations-for-the-wall). The normalized physical equations $M_i$ there act on a pair $(\delta,\eta)$. Through any fixed finite degree their linear parts are
$$
    M_i=\delta+\mathcal L_i\eta+\text{remainder},\qquad
          \mathcal L_i=\sum_{j\ge0}\xi^j R_{ij}(D_\xi),
$$
where each coefficient is rational and bounded at infinity. Here we include the multiplication terms of that proof in $R_{ij}$. Equations (5)–(6) there give expansions to arbitrary fixed order before shrinking the half-disk. For a cutoff degree $J$, after subtracting the terms through degree $J$ the remainder has small Lipschitz and base norms in weight $L+J$ for sufficiently large fixed $L$ and small radius. Only finite products, sums, and divisions by fixed powers of $\xi$ will be needed for any given test. As in that proof, a bounded rational function of $D_\xi$ acts in high weight by its constant at infinity plus $O(1/L)$, using integrations for the proper part. The rule for composition is
$$
                    R(D_\xi)\xi^j=\xi^jR(D_\xi+j).
$$

Take the linear combination $W_3$ of the row differences in (12)–(13) of that proof, using its **finite** comparison operator $P_3$ of degree $2s$. This operation gives a series $W=\sum_{j\ge0}\xi^j B_j(D_\xi)$ multiplying $\eta$, plus a remainder with the same finite-order convention after allowing for the divisions. In particular
$$
       B_0(X)=\frac{H}{X+2s+h_3},\quad H=a(h_3-h_2)\ne0,\qquad
       B_j(\infty)=0\ (j<s),\quad B_s(\infty)\ne0 .               \tag{4}
$$
A change of the polynomial approximations at high orders has no effect on a fixed number of coefficients by the same estimates.

For any series $P=\sum_{j\ge0}\xi^j P_j(D_\xi)$ of this type there is a unique division
$$
                    P=C W+f(\xi),                                 \tag{5}
$$
where $C$ has bounded rational coefficients and $f$ acts by scalar multiplication. In fact, after the lower coefficients have been chosen, put
$$
 \begin{aligned}
    T_m(X)&=P_m(X)-\sum_{l<m} C_l(X+m-l)B_{m-l}(X),\\
    f_m&=T_m(\infty),\qquad C_m(X)=(T_m(X)-f_m)/B_0(X).
 \end{aligned}
$$
The quotient is bounded rational by the simple order of vanishing at infinity in (4). This works for all $m$ successively and requires no infinite sum at any given degree.

For each $P=\mathcal L_i-\mathcal L_1$, the scalar remainder in (5) must be identically zero. Otherwise let $m$ be its first nonzero order. Apply the division through degree $m$ to the **actual equations**, subtracting the finite multiplier of the actual $W_3$ equation, then divide the result by $\xi^m$. The equation is $f_m\eta$ plus an error small in the pair norm. Indeed one can first expand the original rows past $m+2s+2$ to cover all the fixed shifts. The finite bounded multipliers preserve smallness in sufficiently high weight. Together with the original first row this gives leading equations $\delta+k_0\eta$ and $f_m\eta$ with small errors. The [weighted contraction and gluing argument](two-more-coefficients-at-a-smooth-wall.md) then continues the wall analytically, impossible by hypothesis. Thus all row differences are left multiples of $W$. In this argument no norm estimate uniform in $m$ is required.

Apply (5) also to $D_\xi^{-1}$, writing the resulting identity as
$$
                 D_\xi^{-1}-\lambda(\xi)=C W .
$$
Here $C_0(X)=(X+2s+h_3)/(HX)$ is invertible in the bounded rational coefficient ring. Hence $C$ has an inverse by triangular recursion. Taking limits at infinity coefficient by coefficient in (5) shows
$$
                 \lambda=-B_s(\infty)\xi^s/H+O(\xi^{s+1}).
$$
In particular $\lambda$ is nonzero. All row differences are left multiples of $D_\xi^{-1}-\lambda$.

## 2. Interpreting the common factor

Introduce a purely formal symbol $\eta_*$ and act on expressions $\eta_* f$ with $f$ Laurent by
$$
    D_\xi(\eta_* f)=\eta_*(D_\xi f+G f),\qquad
                  G=(1-D_\xi\lambda)/\lambda .
$$
Then $D_\xi^{-1}\eta_*=\lambda\eta_*$. These rules respect all the above products. Indeed $D_\xi+G+h$ on Laurent coefficients is invertible for every constant $h$ by first factoring the multiplier $G$ on the left and using a geometric expansion. The inverse raises degree by $s$ since $G$ has order $-s$. Bounded rational operators thus preserve the degree filtration, and shifted multiplication holds also for their inverses. Formal infinite sums with increasing outer powers of $\xi$ act coefficientwise. Consequently $\mathcal L_i\eta_*$ is independent of $i$.

Change formal coordinates from $\xi$ to the common series $z=z_0(\xi)=\xi+O(\xi^2)$ of the physical first coordinate. In the new variable the action of $D$ on the symbol is multiplication by $1/\tau$, where
$$
                    \tau(z_0(\xi))=\frac{D_\xi z_0}{z_0 G}.
$$
Thus $\tau$ has order $s$. Ordinary integration in $z$ on an input $\eta_* f$ becomes $\eta_* I_\tau f$, by solving $(D+1/\tau)I_\tau f=zf$.

To see which traces this relates, set $B=b+t(z)$ as in the first-difference proof. Its equation (6), on the actual formal coefficients, first takes an unknown axis variation $g_i^*$ to the remote trace $q_i K_i\eta_*$ by the series of integrations with multipliers $(-p(B-b))^j/j!$. The same $g_i^*$ gives the physical trace $q_i\kappa\eta_*$ by the series with multipliers $(-p(S-b))^j/j!$, where $\kappa\eta_*=\mathcal L_i\eta_*$ is independent of $i$. Divide out the symbol. The first input can equivalently be taken at $w=0$ instead of $w=b$ since composing on the right with $\exp(-pb I_\tau)$ changes both multiplier series to those in (2) by the binomial theorem, because $b$ is constant. This is an invertible change of axis input. Both trace operators are the identity plus terms increasing degree, so $\kappa(0)=k_0$ by (2).

## 3. The leading coefficients and the fourth row

Use the notation
$$
   T_W=\sum_{j\ge0}\frac{(-pW)^j}{j!} I_\tau^j,\qquad
              A=T_B T_S^{-1}(\kappa q).                           \tag{6}
$$
The operator acts componentwise. Write $\tau\sim\ell z^s$. Expanding (6) with all differentiations moved to the right gives
$$
                      A=\sum_{m\ge0} C_m(z)D^m q .                 \tag{7}
$$
For $m\ge1$ its coefficients satisfy
$$
        C_m=(-1)^{m+1}c\,\ell^{m+1}z^{\,1+(m+1)s}
                                      +O(z^{2+(m+1)s}).           \tag{8}
$$
Indeed in
$$
               I_\tau=\sum_{j\ge0}(-\tau D)^j\,\tau z
$$
a term with $j$ differentiations raises degree by at least $1+(j+1)s$. Moving $D$ through coefficients costs no powers of $z$. A product with $v\ge1$ integrations leaving $m$ derivatives on $q$ therefore raises degree by at least $v+(m+v)s$. The only contribution at the lowest possible degree for $m\ge1$ is from $-p(B-S) I_\tau$ with exactly $m$ differentiations, all landing on $q$. This gives (8), since $B(0)-S(0)=b$. The no-integration term is scalar multiplication by $\kappa$.

After division of each row by $q_i$, the basis $q,Dq,D^2q,D^3q$ has an invertible constant matrix with entries $(h_i-1)^j$ for $0\le j\le3$. Thus the terms $m\ge4$ contribute only in degrees $\ge 1+5s$ to each of its four coordinates, even if the orders $h_i$ are very far apart. In this basis the last three coordinates of $A$ consequently begin with
$$
       c\ell^2z^{1+2s},\qquad
           -c\ell^3z^{1+3s},\qquad c\ell^4z^{1+4s}.               \tag{9}
$$
By comparing $K_2-K_1$ with (1) we obtain $c\ell^2=-a$. The last coordinate is exactly (3). The middle coordinate can already be read to its leading order from any three rows by using the degree-two basis on those rows, since $1+4s>1+3s$. It distinguishes $\ell$ and $-\ell$.

## 4. Why no later coefficient is free

For a trial $\tau$ of order $s$, the equation for the first ratio in (6) is
$$
                    q_1^{-1}T_B T_S^{-1}(q_1\kappa)=K_1 .
$$
The left operator is the identity plus terms raising degree by at least $1+s$, so it determines $\kappa$ uniquely. If $\tau$ is changed by $\delta z^{s+j}+O(z^{s+j+1})$ with $j>0$, the resulting change of $\kappa$ has order at least $1+s+j$. In fact each changed term contains an integration and at least one factor of $\tau$ has gained $j$ powers. This reasoning also applies after any Euler derivatives of the factors.

In $K_2-K_1$ the entire coefficient $C_0$ in (7) cancels. Every changed term contributing via $C_m$, $m\ge1$, gains at least $j$ powers over the bound in (8). At degree $1+2s+j$ only the single-integration term contributing to $C_1$ can change. Its coefficient is $p(B-S)\tau^2 z\kappa$. The change in the difference of ratios at that degree is therefore
$$
                  2c\ell(h_2-h_1)\delta\ne0
                                  \quad\text{if }\delta\ne0 .      \tag{10}
$$
This solves successively for every coefficient of $\tau$ after the sign choice. Substitution into (6) prescribes both remaining ratios without further integration constants. It proves the theorem.

**What worked.** Dividing by the operator in (4) leaves just scalar multiplication as a remainder. A nonzero coefficient at any finite degree would already give the analytic continuation contradiction. This permits an all-order conclusion while using a separate finite argument at each order. The [checks](check_every_wall_order.py) compute the transfer on nonconstant sample series and test (3), (9), (10) and the shift in (5).

**What remains.** The symbol in Section 2 is a way of testing formal operator equality. No actual nonzero perturbation or convergent series for the boundary was obtained from the symbol. Equations (2)–(3) do not rule out all nonanalytic contacts unless they can be shown incompatible with the actual fields, and the argument concerns just the stated type of contact.
