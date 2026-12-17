# Allowing changes from both coordinate axes at a smooth contact

The [first variation](every-order-at-an-isolated-nonanalytic-contact.md) forced at an isolated nonanalytic contact in the plane fails a [second-order test](the-formal-displacement-stops-at-second-order.md) if only one axis varies. Here we let the second axis vary too. It gives a genuine extra unknown. We obtain an obstruction one order later when the leading coefficient $\ell$ is nonreal.

We use the notation and hypotheses of the two cited notes, including $p=k^2/4$, $V_{zw}=-pV$, $S(0)=0$, $S'(0)=1$, $B(0)=b\ne0$, and
$$
 V(z,S)=V(z,B)=0,\qquad V_z(z,S)=q,\qquad V_z(z,B)=z^e A,
 \qquad A=H_1(\kappa q),\quad \kappa(0)=k_0\ne0.
$$
Write $H=z\tau\sim\ell z^{1+s}$, $s\ge1$, so $E'=E/H$. Here $H$ without a subscript is a scalar. The four rows are real quadratures in real coordinates, in a real basis with distinct orders of $q_i$. The star conjugates coefficients. Hence
$$
 S^*(S(z))=z,\qquad q^*(S(z))=-q(z)/S'(z).
$$
The reflected remote graph, with the coordinates interchanged, has defining function $B^*$ and first derivative data $w^e A^*(w)$. In particular it satisfies the conjugate of the identity for $A$.

## The allowed variations

Use the physical graph, the remote graph and the reflected remote graph, with parameters $z,z,w$ respectively. Take a second symbol $\widehat E$ with $\widehat E(S(z))=E(z)$, so $\widehat H(S)=S'H$ for $\widehat E'=\widehat E/\widehat H$. Its leading scalar is $\ell$, whereas that of $H^*$ is $\bar\ell$.

At the physical graph the field changes by
$$
 \sum_{j=1}^3 t^j \left(E(z)^j V_j(z,w)+\widehat E(w)^j L_j(w,z)\right).
 \tag{1}
$$
At the remote graph keep only the first summands, and at the reflected remote graph only the second. This prescribes which axis data are allowed to change in each of the three local equations. The opposite data at each remote endpoint are fixed. For each $j$ set
$$
 I_j=(1+H\partial_z/j)^{-1}(H/j),\quad
 T_{j,W}=\sum_{l\ge0}\frac{(-pW)^l}{l!}I_j^l,\quad
 H_j=T_{j,B}T_{j,S}^{-1},\quad V_j(z,w)=T_{j,w}g_j(z).
$$
Use the same formulas with $\widehat H,w,B^*,S^*$ to define $\widehat H_j$ and $L_j(w,z)$, with independent input vectors. All input coefficients may be formal Laurent series. These formulas integrate the mixed equation with differentiation of the symbols as prescribed above. No reality condition is placed on the changes.

Let all three graphs move while keeping their four traces zero modulo $t^4$. For the physical graph vary the first coordinate with the second fixed at $S(z)$, and for each remote graph vary the second coordinate in its own chart with the first fixed. Allow arbitrary Laurent displacements at order $j$, multiplied by $t^j E^j$ or $t^j\widehat E^j$ in the corresponding parameter.

**Theorem.** Suppose $\ell\notin\mathbb R$. The first variation
$$
           V_1(z,S(z))=\kappa q,\qquad L_1=0
$$
cannot extend through degree three in (1). The obstruction permits both $L_2$ and $L_3$, even when chosen independently of $V_2,V_3$.

This is a statement about an extension of the indicated first variation. The existence of a family through degree three is an additional hypothesis to be tested, not a consequence yet established for a single nonanalytic wall.

## 1. What second order already forces

Put $\gamma=\bar\ell/\ell$, $\rho=\bar b/b$. Thus $|\gamma|=1$ and $\gamma\ne1$. Use the basis $q,Dq,D^2q,D^3q$ with $D=z\,d/dz$, numbering columns from zero. Denote the coordinates by brackets and let $P_m U=[U]_m-[A]_m[U]_0/[A]_0$. The expansion (5)–(6) of the [second-order proof](the-formal-displacement-stops-at-second-order.md#1-expansion-of-the-two-equations) now reads
$$
 R=\widetilde H_2(q\alpha-L)-A\beta,\qquad
 L=z L_2(S(z),z),\qquad \widetilde H_2=z H_2 z^{-1}.               \tag{2}
$$
Indeed only the physical equation acquires the extra term $L$. The reflected remote equation, with zero first variation, requires
$$
        \widehat H_2 L_2(w,S^*(w))=A^*(w)\delta(w)
$$
for a scalar Laurent series $\delta$. This allows arbitrary reflected displacement, since its multiplier is $w^e/(B^*)'$.

Put $l=[L]_0$. For $l\ne0$ and $m=1,2,3$ we have
$$
 [L]_m/l\sim (-1)^{m+1}p\bar b\,
     \big(\bar\ell^{m+1}-(\ell/2)^{m+1}\big) z^{1+(m+1)s}.          \tag{3}
$$
In fact, $A^*$ is obtained with $H^*$ at the first power, then $\widehat H_2^{-1}$ acts with $\widehat H$ at the second power. As in (7) of the second-order proof, the leading terms with $m$ derivatives on $q^*$ come from one integration in either operator, with opposite signs. Derivatives hitting scalar factors cost at least one more power of $\tau$ if the same $m$ derivatives are to remain on $q^*$. Pulling back by $S$ replaces $w\partial_w$ by $(1+O(z))D$ and $q^*$ by $-q/S'$. Higher columns have higher orders and therefore cannot affect (3). The zeroth coordinate starts with $-z\bar k_0\delta(S)/S'$, so $l=0$ implies $L=0$.

Divide the equation after $P_m$ by $(-1)^{m+1}pb\ell^{m+1}z^{1+(m+1)s}$. Write
$$
 C_\lambda(n)_m=(-1)^m(\lambda^{m+1}-n^{-m-1}),\qquad m=1,2,3.
$$
After multiplying row $m$ by $(-1)^{m+1}$ the leading two columns on the right of (2), for $\alpha-l,-\rho l$, are $C_1(2),-C_\gamma(2)$. For the second column this follows by applying $\widetilde H_2$ to $L$, subtracting its zeroth coordinate times $A/[A]_0$, and using the first column as well. More explicitly, before the row sign the coefficients of $\alpha,l$ are
$$
       2^{-m-1}-1,\qquad
       -(2^{-m-1}-1)-\rho(\gamma^{m+1}-2^{-m-1}).
$$
All omitted terms gain at least one degree relative to the corresponding input order.

The last two rows of the matrix $[C_1(n),-C_\gamma(n)]$ have determinant
$$
 \frac{(\gamma-1)(2\gamma-1)(7\gamma^2+3\gamma+1)}{16}
 \quad(n=2),\qquad
 \frac{2(\gamma-1)(3\gamma-1)(13\gamma^2+4\gamma+1)}{81}
 \quad(n=3).                                                       \tag{4}
$$
Neither vanishes. With $v=\min(0,-e)$, estimates (9) of the second-order proof bound the divided last two entries of $R$ by $O(z^{v-s})$. An input of strictly lower order would give a nonzero leading vector there by (4). Hence both $\alpha$ and $l$ are $O(z^{v-s})$.

Undoing the division gives $P_1R=O(z^{v+1+s})$. But the undivided first entry satisfies
$$
         P_1R=\tfrac12(z^{-e}\kappa-\kappa^2)+O(z^{v+1+s}),
$$
since every term omitted in replacing $A$ by $\kappa q$ and the transfer by the identity has at least one integration. Therefore
$$
             e=0,\qquad k_0=1,\qquad
             \kappa=1+pb H a+o(H)                                 \tag{5}
$$
for some $a\in\mathbb C$. Now $\alpha,l,\beta=O(z^{-s})$, the last estimate by coordinate zero in (2). Formula (5) of the second-order proof bounds the physical displacement at degree two and the right remote displacement divided by $B'$ by $O(1/H)$. The reflected displacement divided by $(B^*)'$ satisfies the same bound by the formula for $l$.

## 2. Reparametrizing the graphs

Use a common parameter $z$ to write points on the three moving graphs in this order,
$$
       (X,B(z)),\qquad (X,S(Y)),\qquad (S(Y),B^*(S(Z))).
$$
The last pair is in the reflected chart. This is obtained successively by solving for the missing coordinate, starting from $B(z)$. At $t=0$ the three unknowns are $z$. All derivatives divided out in this procedure are nonzero Laurent series, even if $B'(0)=0$. Set
$$
     T=tE(z)/H(z),\qquad X=z+H x,\quad Y=z+H y,\quad Z=z+H d,
$$
with $x,y,d$ polynomials in $T$ of degrees one through three, without constant terms. The first variations give $x_1=-1$, $y_1=d_1=\kappa-1$ for their coefficients at $T$. The second coefficients are bounded in $z$ by Section 1. In fact the new contributions from composition and inversion at degree two involve $H E'/E=1$, $H B''/B'=O(z^s)$, or bounded derivatives of the first displacements after factoring out $B'$ and its reflected counterpart.

Use the four columns $Q_m=H^m q^{(m)}$, $m=0,1,2,3$, and identify a vector with the polynomial in $r$ whose coefficients are its coordinates. We take orders in **these coordinates**. Each column, after division by $q_i$ in row $i$ and by $\tau^m$ in column $m$, has leading entries the falling factorials of $h_i-1$. Their matrix is invertible. Hence for $l\ge4$ the coordinates of $Q_l$ are $O(z^{(l-m)s})$ in column $m$. On bounded inputs, modulo positive order in $z$, we can therefore work in $\mathbb C[r]/(r^4)$. In this calculation
$$
 q(z+H x)\ \longleftrightarrow\ e^{rx},\qquad
 H\partial_z\ \longleftrightarrow\ T\partial_T+r.                 \tag{6}
$$
Indeed $H'=O(z^s)$, $H\partial_z T=(1-H')T$, and $H\partial_z Q_m=Q_{m+1}+mH'Q_m$. The derivative $H\partial_z$ on scalar Laurent coefficients gains $s$ degrees. On positive powers of $T$, the operator on the right is invertible. An integration thus introduces a factor $H$ and acts at leading order on degree $n$ by $(n+r)^{-1}$. This also follows by expanding $I_n$ directly. The same calculation at the reflected parameter $S(z)$ introduces $S'H$ instead, with $S'=1+O(z)$.

Put $A_-=-S'A^*(S)$. By (5), (6) and the first-order transfers,
$$
 \begin{aligned}
  A-q &\longleftrightarrow pbH\left(a-\frac{1}{1+r}\right)+o(H),\\
  A_--q &\longleftrightarrow p\bar b H\left(\gamma\bar a-
                                \frac{\gamma}{1+\gamma r}\right)+o(H).
 \end{aligned}                                                     \tag{7}
$$
For the second formula the integration length for the **unperturbed data identity** is $H^*(S)/S'=\gamma H+o(H)$. The varying left terms of (1) use $\widehat H(S)/S'=H$ instead. This difference will matter.

First work through a degree with bounded coefficients $x,y,d$. We explain below how to test a possible pole in the third coefficients. Write $U(X)$ for the sum of the first terms in (1) on $(X,S(X))$ and $W(Y)$ for the sum of the second terms on $(Y,S(Y))$, including their symbols. Write $U_B(X), W_B(Y)$ for the same sums on the two unperturbed remote graphs. We claim
$$
 \begin{aligned}
 U_B(X)&=\int_X^z A(v)\,dv+O(H^3),\\
 W_B(Y)&=-\int_Y^Z A_-(v)\,dv+O(H^3),\\
 0&=\int_Y^X q(v)\,dv+U(X)+W(Y)+O(H^3).                          \tag{8}
 \end{aligned}
$$
All integrals between nearby points mean Taylor expansion, with no choice of integration constant. To check the first equation, integrate the unperturbed $V_z(v,B(z))$ from $z$ to $X$. Replacing it by $A(v)$ costs two more factors of $H$ in the integral. Indeed $V_{zw}=-pV$, the transverse distance is $O(H)$, and $V$ in this strip is $O(H)$ by integrating from the zero graph in the first coordinate. For a precise formal bound parametrize the transverse coordinate by $B(z+H u)$ and the first by $z+H v$. The equation in $u,v$ has a mixed derivative equal to $-pH^2 B'(z+Hu)V$, and the diagonal value is zero with first partial of order $H$. Integration from the diagonal proves the estimate coefficientwise. The other graphs work identically, with a factor $S'$ for the reflected integral. The variations are $O(H)$ by the remote equations, successively in degree, since at the current degree their traces enter without endpoint shifts and transfer is invertible. For them differentiation in the second coordinate at fixed first adds an integration by (1), giving $O(H^2)$. Moving that coordinate a distance $O(H)$ costs $O(H^3)$. This proves (8).

Transfer back to the physical graphs gives, with primitives taken before endpoint substitution,
$$
       U=U_B+pb\,\partial^{-1}U_B+o(H^2),\qquad
       W=W_B+p\bar b\,\partial^{-1}W_B+o(H^2).                     \tag{9}
$$
Here the second primitive in parameter $Y$ includes the factor $S'=1+O(z)$ to leading order. These are the one-integration terms of the inverse transfers. Replacing $B-S$ by $b$ costs $o(H^2)$, and similarly on the other side.

The three integrals of $q$ in (8) add **exactly** to $\int_Z^z q$. Equations (7)–(9) give $\int_Z^z q=O(H^2)$ and hence $d=O(H)$, by comparing successive coefficients of $T$ in coordinate zero. Thus the integral divided by $H^2$ has only coordinate zero to leading order. We may put $d=0$ in the corrections of order $H^2$. No approximation of the three separate leading integrals was needed for this cancellation.

## 3. The cubic compatibility condition

From now on $x,y$ inside the leading expressions denote constant terms in $z$. Set
$$
 I(x)=\frac{1-e^{rx}}r,\qquad J(x)=\frac{x+I(x)}r,\qquad
 F_{\lambda,h}(x)=\left(h-\frac{\lambda}{1+\lambda r}\right)I(x)
                 +J(x)-(T\partial_T+r)^{-1}x .
$$
The divisions by $r$ are performed by Taylor expansion before reduction modulo $r^4$. The contribution from $A-q$ integrated from $X$ to $z$ is $pbH^2(a-1/(1+r)) I(x)$ at leading order. The primitive in (9), evaluated at $X$, contributes $pbH^2$ times the last two terms of $F$. In fact $U_B(X)/H$ has leading polynomial $I(x)$ and $X'=1+T\partial_T x+o(1)$. By the chain rule and (6) the desired primitive divided by $H^2$ solves
$$
       (T\partial_T+r)P=I(x)(1+T\partial_T x).
$$
The asserted expression solves this since $J'=I$ and $rJ=x+I$. It is unique in positive degrees. The same calculation with the negative sign in (8) applies on the reflected side. Consequently the remaining three coordinates of the physical equation, divided by $pb H^2$, require
$$
 [r^m T^n]\left(F_{1,a}(x)-\rho F_{\gamma,\gamma\bar a}(y)\right)=0,
                 \qquad m=1,2,3,\quad n=2,3.                      \tag{10}
$$

Here is a justification that cubic poles do not escape the calculation. If the largest pole order of $x_3,y_3,d_3$ is $M>0$, apply the bounds in (6)–(9) at degree three with every order lowered by $M$. Each occurrence of an unknown cubic coefficient is linear and has no accompanying lower positive degree. In particular the remote equations bound the cubic variation traces by $O(H z^{-M})$, and the errors in (8) by $O(H^3 z^{-M})$. The cancellation of the integrals is unchanged, giving $d_3=O(H z^{-M})$. Take the coefficient at order $z^{-M}$ after division by $pb H^2$. Scalar derivatives still gain $s$ degrees, and all terms built only from lower degrees disappear. Thus one obtains the linear part of (10) at $n=3$, with unknowns the leading coefficients of $z^M x_3,z^M y_3$. Its columns are $C_1(3),-\rho C_\gamma(3)$ by expansion of $F$. By (4) both coefficients vanish, and the bound on $d_3$ excludes it as the source of the maximal pole as well. This proves boundedness and justifies (10) through degree three.

Finally write
$$
       x=-T+x_2T^2+x_3T^3,\qquad y=y_2 T^2+y_3T^3,\qquad
       Q=7\gamma^2+3\gamma+1.
$$
The left contribution from $y$ has no nonlinear terms at these degrees. At degree two the three equations are
$$
   C_1(2)x_2-C_\gamma(2)\rho y_2+
          \tfrac12(1-a,-1,1)^{\mathsf T}=0.
$$
The determinant with the last vector appended to the first two columns (absorbing $\rho$ in $y_2$) is $-(\gamma-1)(2\gamma-1)(aQ-\gamma^2)/32$. Hence
$$
       a=\frac{\gamma^2}{Q},\qquad
       x_2=\frac{8\gamma^3-4\gamma^2-2\gamma-1}{2(\gamma-1)Q},
$$
where the second identity follows from the last two equations. At degree three the new last vector is
$$
        \left((a-1)x_2+1/6,\quad x_2+(a-1)/6,\quad 1/6-x_2\right)^{\mathsf T}.
$$
Appending it to $C_1(3),-C_\gamma(3)$ and substituting gives the necessary equation
$$
 \frac{\gamma^2(3\gamma-1)}{243Q^2}
   (277\gamma^5+9\gamma^4-127\gamma^3-101\gamma^2-32\gamma-5)=0 .
$$
On the unit circle the leading term of the parenthesis has modulus $277$, and all remaining terms together have modulus at most $274$. This contradiction proves the theorem.

**What worked.** The reflected correction can remove the earlier quadratic contradiction at leading order. The cubic equation uses the value of $x_2$ it would force. The [exact checks](check_two_varying_axes.py) derive the vectors from both translated primitives, verify the chain rule and compute both determinants.

**Scope.** If $\ell$ is real, the determinants in (4) vanish. The proof also does not address an arbitrary first variation with both axes already active at degree one. Most importantly, the first-variation argument by itself does not produce (1) through higher degrees. A further implication from a genuine contact is needed to apply this obstruction to the two-wave uniqueness question.
