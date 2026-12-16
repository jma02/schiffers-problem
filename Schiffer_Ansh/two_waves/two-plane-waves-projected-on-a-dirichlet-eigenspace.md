# How much of two plane waves can lie in a Dirichlet eigenspace?

Scale position by the wavenumber $k$, so that the equation is $-\Delta u=u$. Let $C$ be any bounded nonempty open set in $\mathbb R^n$, $n\ge2$, lying in a ball of radius $R$ in these coordinates. Write $\Pi$ for orthogonal projection in complex $L^2(C)$ onto
$$
        V=\{u\in H^1_0(C):-\Delta u=u\text{ weakly in }C\}.
$$
We impose no regularity or connectedness on $C$. All inner products are conjugate linear in the first variable. Write $p_a(x)=\exp(ia\cdot x)$ for a unit direction $a$. For a pair $g_a,g_b$ let $G(g)$ be its matrix of inner products on $C$ in that order. For a two-by-two matrix $M$ write
$$
        T_c(M)=\begin{pmatrix}M_{11}&c M_{12}\\ c M_{21}&M_{22}\end{pmatrix},
            \qquad c=\frac{|a+b|}{2}.
$$

**Theorem 1.** For any two distinct directions, including opposites,
$$
         2T_c(G(\Pi p))\ \preceq\ (1-\varepsilon^2)T_c(G(p)),
      \qquad \varepsilon=\min\left\{\frac12,\frac{1}{6R^2}\right\}.       \tag{1}
$$
Here $L\preceq M$ means that $M-L$ is positive semidefinite. In dimensions $n\ge3$ one may instead take $\varepsilon=\min\{1/2,\pi/(2\sqrt{2}R)\}$.

In particular the squared norm of the projection of a single plane wave is strictly less than half of $|C|$. The two diagonal inequalities alone do not imply the determinant inequality in (1). At opposite incidence $c=0$, so (1) then asserts just the two diagonal bounds. In original coordinates take $R=k$ times the physical radius.

**Consequence for scattering.** If distinct sound-soft obstacles have both patterns equal, choose a bounded component $C$ of an individual exterior outside the closure of the unbounded common exterior, on a side where one exists. As in the [two-pattern test](two-patterns-on-the-observation-sphere.md), each total field $U_j=p_j+w_j$ belongs to $V$ in $C$, where $w_j$ is its scattered part. It follows that
$$
 T_c(G(w))\ \succeq\ \frac{1+\varepsilon^2}{2}T_c(G(p))
                             +T_c(G(U-\Pi p)).                      \tag{2}
$$
Indeed $w_j=(U_j-\Pi p_j)-(p_j-\Pi p_j)$ splits orthogonally, including between different indices. The last term in (2) is positive semidefinite, since $T_c$ takes a convex combination of a matrix and its diagonal. This bounds the scattered fields inside the region of disagreement. It gives no lower bound on the difference of the measured patterns at infinity.

## 1. An estimate for solutions with a common directional derivative

We prove a more general estimate. Use constant Hermitian matrices $\Gamma_j$ of the same size with
$$
       \Gamma_j\Gamma_l+\Gamma_l\Gamma_j=2\delta_{jl} I,\qquad
       \Gamma(v)=\sum_j v_j\Gamma_j,\qquad
       \mathcal D=-i\sum_j\Gamma_j\partial_j.
$$
They exist in all dimensions by the block construction in the [two-pattern test](two-patterns-on-the-observation-sphere.md). Thus $\mathcal D^2=-\Delta I$ and $\Gamma(e)^2=I$ for a unit vector $e$. In this section $\Pi$ acts on columns entry by entry. All norms are $L^2(C)$ norms unless stated otherwise.

**Theorem 2.** Suppose a smooth column $P$ on a neighborhood of $\overline C$ satisfies
$$
              \mathcal D P=P,\qquad \partial_e P=icP,\qquad 0\le c\le1. \tag{3}
$$
Then $2\|\Pi P\|^2\le(1-\varepsilon^2)\|P\|^2$ with the first constant of (1). For any column $Y$ with entries in $V$,
$$
 \|P-(I+\mathcal D)Y\|\ \ge\
               \varepsilon\max\{\|P\|,\|(I+\mathcal D)Y\|\}.          \tag{4}
$$
For example (3) permits any number of plane waves with directions $d$ on the same slice $d\cdot e=c$ of the unit sphere, each with a constant amplitude $A_d$ satisfying $\Gamma(d)A_d=A_d$.

**Proof.** Translate the center of the containing ball to zero. If $V=0$ or $P=0$ there is nothing to prove. For $f,g\in V$,
$$
                         \langle f,\partial_jg\rangle=0.             \tag{5}
$$
Indeed $x_j g\in H^1_0(C)$ and $(-\Delta-1)(x_jg)=-2\partial_jg$. Test against $f$ and use its weak equation. Also $\|\mathcal D Y\|^2=\|\nabla Y\|^2=\|Y\|^2$ by compactly supported approximation and the eigenfunction equation. Consequently
$$
 \|(I+\mathcal D)Y\|^2=2\|Y\|^2,\qquad
              \langle (I+\mathcal D)Y,P\rangle=2\langle Y,P\rangle. \tag{6}
$$
Normalize $\|P\|=1$. Put
$$
       W=\Pi P,\qquad H=P-(I+\mathcal D)W,\qquad
             \delta=\|H\|,\qquad \delta^2=1-2\|W\|^2.                \tag{7}
$$
The identity is (6). Our task is to bound $\delta$ from below independently of $c$.

For a smooth test column $Q$, one integration by parts gives
$$
 \langle P,i(\mathcal D-I)Q\rangle
   =\langle W,i(-\Delta-1)Q\rangle+\langle H,i(\mathcal D-I)Q\rangle. \tag{8}
$$
The differentiated entry moved to the test column comes from $W\in H^1_0(C)$, so there is no boundary integral. In particular no trace of $\mathcal D W$ is required.

Let $s=e\cdot x$ and $J=\Gamma(e)$. Use $Q=sP$ and $Q=sJP$. By (3) and $\mathcal D J+J\mathcal D=-2i\partial_e$ the two tests give
$$
\begin{array}{c|cc}
    Q & i(\mathcal D-I)Q & i(-\Delta-1)Q\\ \hline
    sP  & JP & 2c P\\
    sJP & P+2is(cI-J)P & 2c JP .
\end{array}                                                         \tag{9}
$$
Since $J$ commutes with $\Pi$ and $\langle H,P\rangle=\delta^2$, the first row of (9) in (8) yields
$$
          \langle P,JP\rangle-c=\langle H,(J-cI)P\rangle .
$$
Put $h=\|(J-cI)P\|$ and $t=\sqrt{1-c^2}$. Expanding the square gives
$$
       h^2\le t^2+2\delta h,\qquad
       h\le\delta+\sqrt{\delta^2+t^2}\le t+2\delta.                   \tag{10}
$$
In the second row the term $2is(cI-J)$ is skew-Hermitian. Taking real parts in (8) and using (7) now gives
$$
 \frac{t^2}{4}(1-\delta^2)
 \ \le\ (1-c)\|W\|^2
 \ \le\ \langle W,(I-cJ)W\rangle
 \ =\ \Re\langle H,is(cI-J)P\rangle
 \ \le\ R\delta(t+2\delta).                                         \tag{11}
$$
For the first inequality we used $1-c\ge t^2/2$.

For every unit vector $v$, the one-dimensional Dirichlet inequality on the interval $(-R,R)$, applied to the zero extension on lines parallel to $v$, gives
$$
         \|\partial_v W\|^2\ge \frac{\pi^2}{4R^2}\|W\|^2.
$$
The same estimate for a nonzero element of $V$ and two orthogonal directions shows $R>1$. If $t\ge 1/R$, then (11) forces $\delta\ge t/(6R)$. Otherwise its left side would be at least $35t^2/144$, and its right side less than $2t^2/9$.

For $t<1/R$, take $v\perp e$. Put $\lambda=\pi^2/(4R^2)$, which is at most $1/2$ by the two-direction argument. We have
$$
       \|\partial_e W\|^2\le(1-\lambda)\|W\|^2,\qquad
       \langle\partial_e W,P\rangle=-ic\|W\|^2.
$$
If $W=0$ we are done. Otherwise $W$ and $\partial_e W$ are nonzero and orthogonal by (5). Bessel's inequality for $P$ against these two columns gives
$$
       1\ge\left(1+\frac{c^2}{1-\lambda}\right)\|W\|^2,\qquad
       \delta^2\ge\frac{\lambda-t^2}{1-\lambda+c^2}
                       \ge\frac{\pi^2/4-1}{2R^2}.                   \tag{12}
$$
Both cases give $\delta\ge 1/(6R^2)$. This proves the projection estimate. Finally (6) and Cauchy–Schwarz give
$$
 |\langle (I+\mathcal D)Y,P\rangle|
       \le\sqrt{1-\varepsilon^2}\,\|(I+\mathcal D)Y\|\|P\|.
$$
Expanding the squared difference and completing the square in either norm proves (4), without the normalization.

## 2. The two plane waves

Choose a unit vector $e$ with $a+b=2ce$, taking $e\perp a$ if $a=-b$. Take unit columns $A,B$ satisfying
$$
                \Gamma(a)A=A,\qquad\Gamma(b)B=B,\qquad A^*B=c .
$$
Indeed $\Gamma(a)$ has both signs as eigenvalues, since multiplication by $\Gamma(v)$ for $v\perp a$ a unit vector exchanges the two eigenspaces. Take any unit eigenvector $A$ with eigenvalue $+1$. The matrix relations imply $A^*\Gamma(b)A=a\cdot b$. If $c>0$, set $B=(I+\Gamma(b))A/(2c)$ and use $1+a\cdot b=2c^2$ to check the claims. If $c=0$, take a unit vector in the negative eigenspace of $\Gamma(a)$.

For any complex numbers $\alpha,\beta$, the column
$$
                        P=\alpha A p_a+\beta B p_b
$$
satisfies (3). The squared norms before and after projection are precisely the two quadratic forms for $T_c(G(p))$ and $T_c(G(\Pi p))$ at $(\alpha,\beta)$. This proves (1).

For $n\ge3$ with $V\ne0$, choose a unit vector $v$ perpendicular to both $a,b$ and omit that direction in the operator, using $\mathcal D'=\mathcal D+i\Gamma(v)\partial_v$. Then $\mathcal D'P=P$, and for $W=\Pi P$ the same integration by parts as in (6) gives
$$
 4\|W\|^4=|\langle(I+\mathcal D')W,P\rangle|^2
      \le (2\|W\|^2-\|\partial_vW\|^2)\|P\|^2
      \le (2-\lambda)\|W\|^2\|P\|^2 .
$$
Here $(\mathcal D')^2=-\Delta I+\partial_v^2 I$. This gives the improved value in Theorem 1.

For another consequence of (4), take arbitrary constant columns $u,v$ and $Y=u U_a+v U_b$ in the scattering setting. The plane part $P=(I+\mathcal D)(u p_a+v p_b)$ satisfies (3). Thus
$$
 \|(I+\mathcal D)(u w_a+v w_b)\|
       \ \ge\ \varepsilon\max\{\|P\|,\sqrt 2\,\|uU_a+vU_b\|\}.
$$
This quantifies the exact interior exclusion in the earlier two-pattern test.

## 3. Dependence on size and on the angle

The leading factor $1/2$ cannot be decreased uniformly over all radii in the plane. Let $0<c<1$, $t=\sqrt{1-c^2}$, and take
$$
 C=(0,\pi/c)\times(0,\pi/t),\qquad
 a=(c,t),\quad b=(c,-t),\qquad P=A p_a-B p_b
$$
with the unit columns above. The ground state $\sin(cx)\sin(ty)$ spans $V$. In the first variable, projection of $e^{icx}$ onto $\sin(cx)$ retains half of its squared norm. In the second variable write
$$
           A e^{ity}-B e^{-ity}=(A-B)\cos(ty)+i(A+B)\sin(ty).
$$
Projection onto the sine retains the fraction $(1+c)/2$. Consequently
$$
          \frac{\|\Pi P\|^2}{\|P\|^2}=\frac{1+c}{4}
                         \longrightarrow \frac12\quad(c\uparrow1).
$$
The circumscribed radius is $\pi/(2ct)$. This example restricts the possible dependence on $R$ for the projection theorem. It does not produce scattering obstacles.

The weight on the off-diagonal also matters. For opposite vertical directions the unweighted difference gives $2i\sin y$. In the rectangle $(0,\pi/\sigma)\times(0,\pi/\sqrt{1-\sigma^2})$ the ground eigenvalue is one. As $\sigma\downarrow0$ the fraction of the squared norm retained by the ground state tends to $8/\pi^2>1/2$. Indeed the constant in the first variable has this projection fraction onto the first sine, and the second variable fraction tends to one by rescaling the interval to $(0,\pi)$.

**What worked.** The two tests in (9) place all second derivatives on smooth known functions. The first limits the error in the second. The transverse interval estimate handles the nearly parallel case where (11) alone degenerates. The [checks](check_two_plane_projection.py) test the identities and integrate the rectangle examples.

**What did not work.** Removing $T_c$ would give a false estimate, as the last rectangle shows. More fundamentally, a match requires large scattered fields in a bounded region by (2), but there is no contradiction unless one can control the same fields from above. No such upper bound follows here.
