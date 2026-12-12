# Three independent changes of the two far fields still give only countably many obstacles

Fix $n\ge2$, $k>0$ and two distinct incident directions $d_1,d_2$, including the possibility $d_2=-d_1$. Use bounded sound-soft obstacles with $C^2$ boundary and connected exterior.

**Theorem.** For an arbitrary family of such obstacles, suppose the complex span of
$$
      u_D^\infty(\cdot,d_j)-u_{D'}^\infty(\cdot,d_j),
      \qquad D,D'\ \text{in the family},\qquad j=1,2
$$
has dimension at most three. Then there are at most countably many obstacles in the family.

**Corollary.** In Theorem 2 of the [preceding argument](countability-from-variation-of-the-far-fields.md) one can replace the upper bound nine on the real Dirichlet multiplicity by **eleven**. For a fixed region of disagreement of multiplicity at most eleven, the actual triples of two obstacles and a pair of directions are countable. This applies also to common auxiliary components of arbitrary number, size and position in the fixed-wall setting there.

Indeed the real dimension bound $4+2r\le h$ in (7) of that argument gives $r\le3$ for each fixed pair and passage when $h\le11$. The countable covering and the finite-list argument apply unchanged. In particular if an uncountable collection of triples works on one fixed region, its real Dirichlet multiplicity must be at least twelve.

## 1. A scalar test from the first two derivatives on a wall

We use the reduction in Sections 1–2 of the [flux argument](countability-from-variation-of-the-far-fields.md). If the family is uncountable, reduce to a common ball and minimal complex affine dimension among uncountable subfamilies. Use the row notation, flux pairing and exterior representation there,
$$
 U_D=U_{D_0}+V C_D,\qquad A=[V,U_{D_0}],\qquad
 (C_D+A)^*(C_D+A)=A^*A .
$$
The cases $r\le2$ and $\ker A\ne0$ were already proved there. The kernel argument works at every $r$. Thus take $r=3$, with $V$ a row of three outgoing fields with orthonormal far fields, and $A$ of rank two. Set
$$
 L=(A^*A)^{-1/2},\qquad F=(U_{D_0}-V A)L,\qquad O_D=(C_D+A)L .
$$
In particular
$$
 U_D L=F+V O_D,\qquad O_D^*O_D=I_2,\qquad [F,F]=-I_2 .              \tag{1}
$$
The last equality follows by expanding the pairing using $[V,V]=I_3$ and $[U_{D_0},U_{D_0}]=0$.

Write $F=P L+f$ where $P=(e^{ikd_1\cdot x},e^{ikd_2\cdot x})$ and $f$ is outgoing. The two functions in $f^\infty$ are linearly independent. Otherwise $f c=0$ outside the ball for a nonzero column $c$, by Rellich's lemma. The entire solution $P L c$ has zero flux on a sphere, contradicting $[F c,F c]=-\|c\|^2$.

We will construct a real analytic scalar that is nonzero somewhere outside the ball and vanishes on every relatively open $C^2$ hypersurface patch where $F+V O_D=0$, on any common continuation. This suffices by Section 2 of the flux argument. That proof only uses vanishing on patches and their density of isolated line intersections.

For the calculation multiply both $F,V$ by $e^{-ikd_1\cdot x}$, and denote the combined row by
$$
 R=e^{-ikd_1\cdot x}(V,F),\qquad
 H=\operatorname{diag}(I_3,-I_2).
$$
At each point define $g=R H R^*$ and the pairing
$$
 B(Y,Z)=g\,Y H Z^*-(Y H R^*)(R H Z^*) .                           \tag{2}
$$
On a patch where $F+V O_D=0$, the row $R$ and both derivatives along any $C^2$ curve in the patch lie in the same subspace $\{(v,-v O_D)\}$. On this subspace the form $H$ has rank one since $I_3-O_D O_D^*$ is an orthogonal projection of rank one. Therefore (2) vanishes for any two of those derivatives, also at points where $g=0$.

Put $\nu=(d_2-d_1)/|d_2-d_1|$ and fix a unit vector $e\perp\nu$. In the plane spanned by $e,\nu$ consider a curve with velocity $t=e+z\nu$ and acceleration $y\nu$, parameterized by its $e$ coordinate. Subscripts on $R$ denote ordinary directional derivatives at the point, with $R_{tt}$ the Hessian applied twice to $t$. We need the three equations
$$
 q(z)=B(R_t,R_t)=0,\qquad
 a(z)+y b(z)=B(R_t,R_{tt}+yR_\nu)=0,\qquad
 c(z)+y d(z)=B(R_{tt}+yR_\nu,R_t)=0 .                             \tag{3}
$$
These formulas first define polynomials for **real** $z,y$. Extend them as polynomials over $\mathbb C$ by leaving $z,y$ unchanged when conjugating the rows. This convention is essential when checking for common complex roots. Let
$$
 p(z)=a(z)d(z)-b(z)c(z),\qquad
 G_e=|B(R_\nu,R_\nu)|^2\,|\operatorname{Res}_{2,4}(q,p)|^2.         \tag{4}
$$
The resultant is the Sylvester determinant with degree bounds 2 and 4. If the coefficient of $z^2$ in $q$ is nonzero, it vanishes precisely when $p$ vanishes at a root of $q$. This follows by the product formula, including a drop in the degree of $p$.

On any wall patch as above, $G_e$ vanishes. At a point where $\nu$ is tangent, a curve on the hypersurface with velocity $\nu$ gives $B(R_\nu,R_\nu)=0$. Otherwise the patch is a graph in the $\nu$ direction, and restricting that graph to an $e$ line gives (3). The argument uses only two derivatives of the wall.

## 2. The scalar test is nontrivial

We show $G_e$ is nonzero somewhere outside the ball. The issue is to exclude even *complex* solutions of (3) at a suitable real point, since (4) is the scalar to be continued.

For $|\sigma|=1$ define rows in $\mathbb C^2$ by
$$
       u=(1,\sigma)L,\qquad b_0=ik|d_2-d_1|(0,\sigma)L ,
$$
and let $\Pi$ be the Hermitian projection of rows onto $u^\perp$. Thus $b_0\Pi\ne0$. We can choose $\theta\in S^{n-1}$ and $\sigma$ such that, with $\ell=k(\theta-d_1)\cdot e$,
$$
 \ell\ne0,\qquad \theta\cdot\nu\ne0,\qquad
 V^\infty(\theta)\ne0,\qquad
 \|f^\infty(\theta)\Pi\|^2\ne\|V^\infty(\theta)\|^2.              \tag{5}
$$
Here is the verification of the last requirement. Write $a=f^\infty(\theta)L^{-1}=(a_1,a_2)$. If equality held for every $\sigma$ at every $\theta$ in the indicated open set, the two-dimensional determinant formula for projection would give
$$
 |\det L|^2\,|a_2-\sigma a_1|^2
       =\|V^\infty(\theta)\|^2\,\|(1,\sigma)L\|^2 .
$$
The constant and first Fourier coefficients in $\sigma$ would make
$a_1\overline{a_2}/(|a_1|^2+|a_2|^2)$ constant on that set. The denominator is nonzero by the displayed equality. On a connected open subset with $a_2\ne0$, the ratio $a_1/a_2$ then has only finitely many possible values, since $z/(1+|z|^2)$ has finite fibers. Thus the ratio is constant there. Analyticity gives dependence of the two components on the sphere, already excluded by (1). The other exclusions in (5) remove only proper closed sets with empty interior, by analyticity. This proves (5).

Take points $x=s\theta$ with $s\to\infty$ chosen to satisfy $e^{ik(d_2-d_1)\cdot x}=\sigma$. This uses $\theta\cdot\nu\ne0$. Pass to a subsequence on which $e^{ik(s-d_1\cdot x)}$ tends to $\omega$ of modulus one. Let $\epsilon=s^{-(n-1)/2}$ and put $v=\omega V^\infty(\theta)$, $f_0=\omega f^\infty(\theta)$. The row and its first two derivatives satisfy
$$
\begin{aligned}
 R&=(0,u)+O(\epsilon),&
 R_\nu&=(0,b_0)+O(\epsilon),\\
 R_e&=i\ell\epsilon(v,f_0)+o(\epsilon),&
 R_{ee}&=-\ell^2\epsilon(v,f_0)+o(\epsilon),\\
 R_{e\nu}&=O(\epsilon),& R_{\nu\nu}&=O(1).
\end{aligned}                                                       \tag{6}
$$
These follow by differentiating the exterior layer representation on a sphere. The incident part after the phase multiplication is constant in direction $e$.

For large $s$, divide (2) by $g$ since $g\to-\|u\|^2$. The limiting form after division is the positive product on the first three entries minus the product of the projections by $\Pi$ on the last two entries. Choose a unit coordinate on the one-dimensional space $u^\perp$ and denote $b_0\Pi,f_0\Pi$ in this coordinate by $\beta,\gamma$. By (5),
$$
               \beta\ne0,\qquad N=\|v\|^2>0,\qquad |\gamma|^2\ne N.
$$
The leading coefficient of $q/g$ tends to $-|\beta|^2$. Its linear and constant coefficients are $O(\epsilon)$ and $O(\epsilon^2)$, respectively. Thus every root is $O(\epsilon)$.

If the resultant vanishes along a subsequence, choose a common root $z$ and pass to $z/\epsilon\to Z$. Put
$$
      h=\beta Z+i\ell\gamma,\qquad
      h_-=\overline\beta Z-i\ell\overline\gamma .
$$
By the convention in (3), $Z$ occurs in both expressions. Dividing $q=0$ by $g\epsilon^2$ and using (6) gives
$$
                             h h_-=\ell^2 N.                       \tag{7}
$$
In particular neither factor vanishes. The two coefficients $b/(g\epsilon),d/(g\epsilon)$ tend respectively to $-h\overline\beta,-\beta h_-$. They are nonzero for all sufficiently large $s$. Since $p=0$, one value of $y$ satisfies both remaining equations in (3). It is $O(\epsilon)$ since $R_{tt}=O(\epsilon)$ by (6). Passing to $y/\epsilon\to Y$, these equations divided by $g\epsilon^2$ give
$$
\begin{aligned}
 h(\overline\beta Y-\ell^2\overline\gamma)&=-i\ell^3 N,\\
 (\beta Y-\ell^2\gamma) h_-&=i\ell^3 N .
\end{aligned}
$$
Use (7) in the first equation to obtain $Y=-i\ell Z$, and in the second to obtain $Y=i\ell Z$. Thus $Z=0$, and (7) gives $|\gamma|^2=N$, contrary to (5).

As an algebra check, the [symbolic script](check_three_changes.py) eliminates $Y$ between the two limiting mixed equations and takes the resultant in $Z$ with (7), using the actual degrees of the limiting polynomials. It gives $-4N^2|\beta|^6\ell^8(|\gamma|^2-N)$ with its sign convention. The sequence argument handles possible changes of degree before taking the limit.

Consequently the leading coefficient and the resultant in (4) are both nonzero at some exterior point. This proves the needed property of $G_e$. On each rational passage where all rows continue, its real analytic continuation is therefore nontrivial. Applying the [passage and countability proof](countability-from-variation-of-the-far-fields.md) with this $G_e$ proves the theorem.

**What worked.** With three independent outgoing changes the flux identity leaves one extra dimension. Restricting the resulting form to the row and the first two derivatives on a wall gives an equation independent of the choice of obstacle. The two orders of differentiation in the mixed pairings lead to opposite signs in the limiting equations. This is why testing only the tangent would not suffice.

**Where this stops.** With four outgoing changes the form on the candidate wall can have rank two. The three scalar identities in (3) then need not hold. Countability also leaves open the possibility of an isolated pair with equal two-wave data.
