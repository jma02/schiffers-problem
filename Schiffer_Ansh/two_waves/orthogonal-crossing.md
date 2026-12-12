# Four Helmholtz solutions at a right-angle crossing

Fix $k>0$. Suppose four linearly independent real analytic solutions of

$$
                 \Delta u+k^2u=0
$$

in a planar neighborhood of a point vanish on the same two regular analytic curves meeting at a right angle there. Independence is over the reals on the neighborhood. We classify the two curve germs. The application concerns two prescribed plane waves, including opposite directions.

**Theorem.** After a rigid motion put the crossing at zero and the tangents on the coordinate axes. Either one curve is a line locally, with the other symmetric about it, or there are real $A,B,\gamma$, with $AB\ne0$, such that the curves are locally

$$
 \begin{aligned}
 (B X-A Y)^2&=2B Y+\gamma Y^2,\\
 (B X-A Y)^2&=-2A X-\gamma X^2 .
 \end{aligned}
 \tag{1}
$$

For $\gamma\ne0$ these are a confocal ellipse and hyperbola. For $\gamma=0$ they are two parabolas with a common focus. Both alternatives admit arbitrarily many independent local solutions. Local multiplicity alone therefore cannot eliminate all crossings.

**Scattering consequence.** Consider two bounded planar sound-soft obstacles with connected exteriors. Suppose a right-angle crossing of their boundaries is on the frontier of the unbounded common exterior. Any two distinct incident plane waves at the same wavenumber distinguish the obstacles in either of these cases.

* Both boundary components through the crossing are real analytic all the way around. Other components may be present.
* Both obstacles are convex with $C^2$ walls. More generally it suffices that each tangent at the crossing supports its entire obstacle.

The argument for initially $C^2$ arcs uses the project's [analytic continuation through transverse crossings](../scratchpad2/transverse-crossing-descent.md). For analytic arcs the local theorem applies directly. We give the scattering argument in Section 5.

## 1. Normalizing the two curves

Use a complex physical coordinate $X+iY=F(w)$ with $F(0)=0$, $F'(0)=1$, carrying the real axis to the first curve. Write

$$
 F'(w)=\sum_{r\ge1} a_r w^{r-1},\qquad a_1=1 .
$$

We use changes of parameter with real Taylor coefficients on the real axis. At degree $r$ a substitution $w\mapsto w+\tau w^r$ adds $r\tau$ to $a_r$ without changing earlier terms. On the second curve it changes the angular coefficient at order $r-1$ by $-\tau\Im(i^{r-1})$, since the second tangent is imaginary. For $r$ even kill this angular coefficient. For odd $r>1$ kill $\Re a_r$. Thus we can work with

$$
 \Re a_r=0\quad(r>1\text{ odd}),\qquad
 \theta(\rho)=\pi/2+\sum_{M\ge2,\ M\ {\rm even}} e_M\rho^M
 \tag{2}
$$

on the second ray, in polar coordinates $w=\rho e^{i\theta}$. These are formal changes only. Each finite calculation uses an actual invertible polynomial change to the requisite order. At the end we identify the geometric Taylor series of the original analytic curves, so convergence of the sequence of changes is unnecessary.

Every nonzero solution has a harmonic leading term. Vanishing on the two tangents forces its degree $n$ to be even and positive, and the leading space at degree $n$ is one-dimensional, spanned by $\rho^n\sin(n\theta)$. Cancel leading coefficients successively in the four-dimensional solution space. This gives four solutions with four distinct positive even leading orders. The orders stay unchanged by (2).

## 2. The compatibility calculation

Use $w,v$ as independent variables, with $v=\bar w$ on the physical slice. The pulled-back equation is

$$
 U_{wv}=\tau F'(w)\overline{F'(\bar v)}U,\qquad \tau=-k^2/4.
 \tag{3}
$$

Multiply a real solution by a complex constant to give leading term $w^n-v^n$. One integration step on a monomial $w^a v^b$, using indices $(r,s)$ of the two derivative series, produces

$$
  \tau a_r\bar a_s\frac{w^{a+r}v^{b+s}}{(a+r)(b+s)}.
 \tag{4}
$$

At each higher degree the only additional freedom is a linear combination of pure powers. Here is a convenient way to choose them. For a monomial with its coefficient suppressed, use the following table after integration.

| Parities of $a,b$ in $w^a v^b$ | Subtract |
|---|---|
| odd, even | $w^{a+b}$ |
| even, odd | $v^{a+b}$ |
| even, even | $(w^{a+b}+v^{a+b})/2$ |
| odd, odd | $0$ |

The two odd-degree rows enforce zero on both axes. At an even degree the sums of coefficients with both exponents even and with both exponents odd must vanish separately for zero traces on the two axes. The even-even subtraction kills the first sum. No pure power affects the second. Denote the second sum in degree $n+M$ by $O_M(n)$ for the normalized recursion (4) with the table, starting at $w^n-v^n$.

Suppose the earlier $e_j$ vanish and the earlier even compatibility sums vanish identically for all positive even leading orders. At degree $n+M$, where $M$ is even, the condition is

$$
 \frac{O_M(n)}{2in}=\frac{(-1)^{M/2}}{2} e_M.
 \tag{5}
$$

Indeed horizontal vanishing makes the even-even sum the negative of the odd-odd sum. Thus the value on the vertical axis is $-2 i^{n+M}O_M(n)$. The angular deviation in (2) adds $2in i^n e_M$ from the leading term. This gives (5). The even-even subtraction of the table is used to compute $O_M(n)$, which does not use the pure powers at this last degree.

There is no loss from the arbitrary free antisymmetric pure powers at preceding even degrees. An extra multiple of $w^{n+j}-v^{n+j}$ contributes at offset $M-j$ for that later leading order, hence contributes zero by the induction hypothesis. This is why each step below establishes an identity for **all** positive even $n$ before passing to the next step.

### The four coefficients needed

For two lists $I,J$ of the same length let $C(I;J)$ be the odd-odd sum after using the indices of $I$ in the first slot and those of $J$ in the second, summed over distinct orderings in each slot. Omit $\tau$ and the $a_r,\bar a_s$ in this definition. In particular exchanging the lists negates $C$, by exchanging the variables and the sign of the leading term. For positive even $p,q$ the identities are

$$
\begin{aligned}
 C(p+1;1)
 &=\frac{np}{(p+1)(n+1)(n+p+1)},\\
 C(p,1;q,1)
 &=\frac{n(p-q)}{(n+1)(n+p+1)(n+q+1)(n+p+q+1)},\\
 C(p,p,1;1,1,1)
 &=\frac{-2n(p-2)(p-1)}
 {3(n+1)(n+3)(n+p+1)(n+p+3)(n+2p+1)(n+2p+3)},\\
 C(2,q,1;1,1,1)
 &=\frac{n(q-4)(q-2)}
 {3(n+1)(n+3)(n+5)(n+q+1)(n+q+3)(n+q+5)}\quad(q>2).
\end{aligned}
\tag{6}
$$

For reproducibility, the following finite sums give the algebra behind (6). Put $E_{a,b}=w^av^b$ and let $P E_{a,b}$ be this monomial minus the entry in the table. Define

$$
 L_{r,s} E_{a,b}=\frac{P E_{a+r,b+s}}{(a+r)(b+s)},\qquad
 T_{r,s} E_{a,b}=\frac{\mathbf 1_{a+r,\ b+s\ \mathrm{both\ odd}}}{(a+r)(b+s)}.
$$

Use $E=E_{n,0}-E_{0,n}$. The first line is $1/(n+p+1)-1/((n+1)(p+1))$. The second is obtained by adding

$$
 (T_{1,1}L_{p,q}+T_{1,q}L_{p,1}
    +T_{p,1}L_{1,q}+T_{p,q}L_{1,1})E.
$$

For the last two lines put $L_r=L_{r,1}$ and $T_r=T_{r,1}$. In the third line add

$$
 (T_1 L_p L_p+T_p L_1 L_p+T_p L_p L_1)E.
$$

For the fourth add the six terms $T_r L_s L_t E$ over the permutations of $(2,q,1)$. In each sum substitution of the table and reduction to a common denominator give (6). The accompanying [exact check](check_orthogonal_crossing.py) expands these sums and clears denominators symbolically, leaving $n,p,q$ variable.

Two bookkeeping facts simplify the use of (6).

* An integration word of length $l$ contributes at offset $M$ equal to the sum of all $2l$ indices. The table preserves each exponent's parity separately. To contribute to $O_M$, the sum of the indices on each side must be odd. In particular the number of **even** indices on each side has parity $l-1$.
* An index list and its interchange together contribute $2i\tau^l C(I;J)$ times the imaginary part of the product of the $a_r$ on the first side and $\bar a_s$ on the second. This vanishes for a real product. If all earlier odd-index coefficients beyond $a_1$ are zero, the new odd-index coefficient $a_{M-1}$ occurs only in the first line of (6), with $p=M-2$. No word of length two or more can contain it at this offset.

Finally set $x=n(n+M)$ and $D_j=(n+j)(n+M-j)=x+j(M-j)$. After division by $n$, the successive terms in a given application of (6) below have the forms

$$
 1,\qquad \frac1{D_1},\qquad
 \frac1{D_1D_j},\qquad
 \frac1{D_1D_jD_l}.
\tag{7}
$$

Each is multiplied by a scalar independent of $n$. A combination vanishing at four distinct positive $n$ has all four scalars zero. Clearing the last denominator gives a polynomial of degree at most three in $x$, with successive numerator degrees $3,2,1,0$. The same conclusion applies to any initial part of (7).

## 3. The first nonzero bending terms

Let $p$ be the first even index with $\Re a_p\ne0$, and $q$ the first even index with $\Im a_q\ne0$, allowing infinity. At $M=2$ the only word gives zero by antisymmetry, hence $e_2=0$. At each later even offset where there is no nonreal contribution from even indices, (5) has just the constant and the first fraction of (7). Thus $e_M=a_{M-1}=0$ by (2), (5) and (6).

If one index is infinite this argument continues forever. Indeed the total number of even indices in an admissible word is even, so a product made of purely real, or of purely imaginary, even-index coefficients and copies of $a_1$ is real. One image axis is then straight and the other is symmetric about it, as seen by evaluating the series on the axes.

If $p,q$ are finite and distinct, the first possible nonreal contribution from even indices is at $M=p+q+2$. At least one factor with each of the two different real and imaginary parts is needed. Length one cannot use even indices at all, and length two requires one even index per side. At this first offset the extra term is exactly the second line of (6) times $2i\tau^2\Im(a_p\bar a_q)$. Its multiplier is nonzero, whereas (5) and (7) with $j=p+1$ force it to vanish. This excludes unequal first indices.

Suppose now $p=q$ and write $c=a_p$, so $\Im(c^2)\ne0$. Through $M=2p+2$ the only new candidate product is $c\bar c$, real. At $M=2p+4$ there are two possible additional terms:

* The length-two term of (6) with indices $p,p+2$ and factor $\Im(c\bar a_{p+2})$.
* The length-three term of (6) with the two indices $p,p$ on the same side and factor $\Im(c^2)$.

There is no room for further terms because each other index costs at least one and the parity rule applies. These give (7) with $j=p+1$ and $l=3$. If $p>2$ the cubic coefficient in (6) is nonzero, a contradiction. Thus $p=2$. In this case that coefficient vanishes and the length-two term forces $a_4/c$ to be real. All $e_M$ through $8$ and odd-index coefficients $a_3,a_5,a_7$ have also vanished.

## 4. The remaining series is determined

Put $\gamma=-2a_4/c\in\mathbb R$. The comparison map is

$$
 F_*'(w)=1+\frac{c w}{\sqrt{1+\gamma w^2}},\qquad F_*(0)=0 .
\tag{8}
$$

First, its straight parameter axes give zero compatibility sums for every order. To see this let $S''=\gamma S$, $S(0)=0$, $S'(0)=1$, and substitute $w=S(\zeta)$. This real odd substitution preserves both axes. For $G=F_*\circ S$ we have $G'=S'+cS$ and $G'''=\gamma G'$. Thus $\partial_{xy}|G'(x+iy)|^2=0$, so the pulled-back potential splits as a sum $V_1(x)+V_2(y)$. For every real $\lambda$ solve

$$
 f''+(V_1-\lambda)f=0,\qquad
 g''+(V_2+\lambda)g=0,\qquad f(0)=g(0)=0,\quad f'(0)=g'(0)=1.
$$

The product $fg$ vanishes on both axes. For each $m\ge1$, its $(m-1)$st derivative in $\lambda$ has leading degree $2m$. Indeed the coefficients of $x^d$ in $f$ have parameter degree at most $\lfloor(d-1)/2\rfloor$, with top coefficient $1/(2m-1)!$ at $x^{2m-1}$, by the equation. The same degree bound holds for $g$, and the term $x^{2m-1}y$ survives. This gives a solution at every positive even leading order. Induction in (5) therefore gives zero normalized compatibility sums for (8). In the straight-line alternative the symmetric curve can be parametrized by $x=h(y)$ with $h$ analytic even and the symmetry axis horizontal. Analytic Cauchy data $u=0$ and arbitrary odd analytic normal derivative on that curve give odd solutions under reflection in the line by uniqueness. This proves the local existence assertion in both cases.

If an even coefficient first differs from (8) at index $q\ge6$, write $\Delta=a_q-a_q^*$. Compare the recursions. A new even index needs a second even index, and the shortest possible contribution of $\Delta$ is at $M=q+4$. Before that offset the same constant and first fraction argument gives all $e_M=a_{M-1}=0$. At $M=q+4$ the new term is the length-two coefficient for $2,q$. Hence $\Im(c\bar\Delta)=0$, so $\Delta$ is a nonzero real multiple of $c$. Again $e_M=a_{M-1}=0$.

At $M=q+6$ the possible differences beyond the constant and first fraction are precisely the following.

* At length two, the pair $4,q$ gives zero difference since $a_4$ and $\Delta$ are real multiples of $c$. The pair $2,q+2$ gives the second line of (6) with $p=2$ and second index $q+2$.
* At length three the changed index $q$ must be on the same side as index $2$, with all other indices one. This gives the last line of (6) with factor $\Im(c\Delta)$.

At length at least four the minimum cost of a changed word is $q+2+6>q+6$. The displayed terms give (7) with $j=3$, $l=5$. Since $q\ge6$, the last coefficient in (6) is nonzero and (7) forces $\Im(c\Delta)=0$. This contradicts $\Im(c^2)\ne0$. All the even coefficients therefore agree with (8). The earlier comparison now applies at every offset to the remaining odd coefficients and $e_M$, giving equality to all orders.

Write $c=A+iB$. Integrating (8) gives $F_*(w)=w+c(\sqrt{1+\gamma w^2}-1)/\gamma$, with the quotient interpreted as $w^2/2$ at $\gamma=0$. Substituting the two axes gives (1). Each original curve has the same graph Taylor series as its claimed analytic model since the formal parameter changes have derivative one. The original analytic curves thus agree locally with these models.

For clarity, when $\gamma\ne0$ translate the origin to $(-A/\gamma,-B/\gamma)$. The matrices of the two quadratic forms before normalizing the right sides are

$$
 H_1=\binom{B}{-A}(B,-A)-\gamma\,\mathrm{diag}(0,1),
 \qquad H_2=H_1+\gamma I.
$$

The right sides are $-B^2/\gamma$ and $A^2/\gamma$. The determinants are $-B^2\gamma$ and $A^2\gamma$. Thus one conic is an ellipse, the other a hyperbola. Their normalized inverse matrices differ by $\gamma^{-1}I$ up to order, by the two by two adjugate formula. This is the confocal condition in their common principal axes. When $\gamma=0$, put $C=\sqrt{A^2+B^2}$ and use coordinates $s=(AX+BY)/C$, $t=(BX-AY)/C$. Completing the squares gives the common focus $(s,t)=((B^2-A^2)/(2C^3),-AB/C^3)$.

## 5. Application to two physical waves

At an exposed crossing, equal far fields give equal total fields in the adjacent common exterior sector by Rellich's lemma and unique continuation. With analytic arcs each native field extends analytically through its Dirichlet wall by analytic boundary regularity. Their extensions agree by equality on the sector, so both vanish along both arcs. For a $C^2$ crossing, apply [the transverse crossing argument](../scratchpad2/transverse-crossing-descent.md) to the two real components of each wave to get the same conclusion.

The four real components are independent. Indeed, a relation $\Re(c_1U_1+c_2U_2)=0$ continues to the connected physical exterior of either obstacle. The real incident sum tends to zero at infinity and is identically zero by averaging over large balls. For nonopposite distinct directions this forces both coefficients to vanish. For opposite directions the outgoing combination is then purely imaginary, hence also incoming and zero. Its incident combination would have to vanish on the entire boundary. A function constant on each line perpendicular to the incident axis and zero on the boundary of a bounded open solid vanishes inside by following these lines to their endpoints. This again forces both coefficients to vanish.

If both wall components are analytic closed curves, an open line or conic arc continues along the entire corresponding component by the real analytic identity theorem applied to its polynomial. A line, a parabola and a hyperbola contain no closed regular Jordan component. At least one of these must occur, giving the first contradiction.

For supporting tangents a straight arc of one wall supplies a zero ray of the other obstacle's total field. The half-ray directed into the other obstacle's exterior stays there by support and orthogonality. The zero continues to infinity, impossible because the incident wave has modulus one and the scattered field decays.

In the curved case write $f(t)=(\sqrt{1+\gamma t^2}-1)/\gamma$ and $g(t)=(\sqrt{1-\gamma t^2}-1)/\gamma$ with the limiting meanings at zero. The first curve is $(t+Af(t),Bf(t))$ and the second $(Ag(t),t+Bg(t))$. If $\gamma\le0$, the supporting line of the first obstacle puts that obstacle in $BY\ge0$ since the first curve bends into this side. On the second curve choose $Bt<0$. Then $BY=Bt+B^2g(t)<0$ along this entire unbounded half-curve, since $g(t)\le0$ and is defined for all real $t$. The first total field vanishes along its starting arc and consequently on the whole half-curve. If $\gamma>0$ use the second obstacle, contained in $AX\le0$, and the first curve with $At>0$. There $AX=At+A^2f(t)>0$ all the way to infinity. Either case contradicts the plane-wave asymptotic. This completes the proof.

**What worked.** Four distinct leading orders determine three independent geometric coefficients and one angular error at a time. The remaining family is exactly the one for which separation of variables provides local examples.

**What remains.** The two geometric arguments at infinity need global analyticity of the marked components or suitable support. Another component can block the indicated half-curve. Other angles and pairs without a crossing are separate cases. The proof uses four independent solutions and does not establish the same classification for a single incident plane wave.
