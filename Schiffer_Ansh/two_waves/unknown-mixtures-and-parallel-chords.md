# Unknown mixtures of incident waves and parallel chords

Fix $k>0$ and a finite set $S=\{d_1,\ldots,d_M\}\subset S^{n-1}$, $M\ge2$, $n\ge2$. Let $s$ be the largest number of unordered pairs in $S$ whose chords are parallel to the same line. Thus $1\le s\le\lfloor M/2\rfloor$, since a line meets the unit sphere in at most two points. Write
$$
       p_c(x)=\sum_{i=1}^M c_i e^{ik d_i\cdot x},
                  \qquad c\in\mathbb C^M .
$$
For an admissible sound-soft obstacle $D$ let
$$
       F_D c=\sum_{i=1}^M c_i u_D^\infty(\cdot,d_i).
$$
The obstacles are bounded open sets with $C^2$ boundary and connected exterior. They may be disconnected.

**Theorem 1.** Fix a complex space $V$ of far fields of at most countable algebraic dimension. There are at most countably many obstacles for which
$$
                   \dim_{\mathbb C}\{c:F_D c\in V\}>s.               \tag{1}
$$
Both the coefficients and the subspace of admissible coefficients may vary with $D$. In particular if no two chords are parallel, it suffices to have two independent mixtures, even when none of the individual patterns are known to belong to $V$.

For a fixed reference $D_*$, take $V=\operatorname{range} F_{D_*}$. Then at most countably many $D$ can agree with $D_*$ on more than $s$ independent mixtures from this list of incident directions. Even a range intersection of dimension greater than $s$ suffices for countability. We may enlarge $V$ by any countably generated error space. The conclusions allow an infinite number of exceptional obstacles.

**Relation to earlier results.** When the inputs are prescribed individual plane waves the [one-wave proof](one-wave-in-any-finite-dimensional-space.md) already gives countability with just one input. See also the [earlier two-wave proof](two-waves-in-any-finite-dimensional-space.md) and [an alternative argument in a boundary chart](countably-many-obstacles-with-two-patterns-in-a-finite-space.md). The issue in (1) is that even the incident coefficient subspace is unknown. The same input need not recur in any two experiments.

## 1. A sharp local statement

Let $E$ be connected, open and contain the exterior of a ball. Let $W$ be a finite-dimensional complex space of outgoing Helmholtz solutions on $E$.

**Theorem 2.** Set $r=s+1$. A single nonzero real analytic function on $E$ vanishes on every open $C^1$ hypersurface patch on which
$$
                     p_{c_j}+w_j=0,\qquad 1\le j\le r,               \tag{2}
$$
for some independent $c_1,\ldots,c_r\in\mathbb C^M$ and some $w_j\in W$. Both lists can be chosen separately on every patch.

This threshold is sharp **for the local statement**. Choose $s$ parallel chords $d_i-d_{i'}=\lambda_i b$ for a unit vector $b$. For every real $t$ the $s$ independent mixtures
$$
               e^{ikd_i\cdot x}-e^{ik\lambda_i t}e^{ikd_{i'}\cdot x}
$$
vanish on $b\cdot x=t$. The pairs have disjoint supports. These hyperplanes fill space even with $W=0$. They do not give bounded scattering obstacles.

We use the formal calculation in [the common-wall proof, Sections 1–3](common-walls-in-a-finite-space-of-outgoing-fields.md). We detail the changes for varying incident mixtures. The extra input is [Ax's power series theorem, as stated in Kirby, Theorem 5.2](https://arxiv.org/pdf/1801.08765#page=8). In one variable, for $q$ rationally independent power series $f_l$ with zero constant terms it gives
$$
       \operatorname{trdeg}_{\mathbb C}\mathbb C(f_l,e^{f_l}:1\le l\le q)
                                                                  \ge q+1 . \tag{3}
$$
Indeed at least one derivative is nonzero. This is the proved zero-constant-term theorem, and also applies to finitely many Puiseux series of positive order after a common root of the variable.

### A formal common curve

Use the displaced variables $x=R\omega$, $y$ as in the common-wall proof. Divide each field by $e^{ikR+ik\omega\cdot y}$ and absorb the nonzero incident factors depending on $R$ into the unknown columns. In place of the incident exponentials in that proof use
$$
             \sum_i c_{ji} e^{L_i(y)},\qquad
                      L_i(y)=ik(d_i-\omega)\cdot y .                 \tag{4}
$$
The outgoing basis terms are exactly the normalized $H_l$ there. Require a nonzero $r$-row minor of $(c_{ji})$ by introducing the reciprocal of the minor as an unknown. There are finitely many choices. Use the same simple derivative test on row one and every iterated tangent test on the other rows. The regular points of row one are dense on a real patch by the zero Cauchy data argument, since a nonzero incident sum cannot decay at infinity.

These are polynomial equations in finitely many unknowns. As in Sections 1–2 of the common-wall proof, inconsistency over the algebraic closure of $\mathbb C((R^{-1/2}))$ on a suitable ray suffices. In detail, if inconsistent, a finite polynomial certificate for one gives equality of ranks in a linear coefficient system. All minors of all possible such systems are polynomial expressions in the outgoing jets and the coefficients of the exponentials (4). The latter depend only on $\omega$. The Laplace integral argument there still applies. Thus on a common choice of ray all nonzero minors retain their ranks under formal evaluation. Transfer the certificate to analytic coefficients, undo the normalization as in that proof, clear denominators and multiply over the finitely many tests.

In choosing $\omega$ also require the following properties.

* $S\cup\{\omega\}$ has $M+1$ elements, and no new chord is parallel to any other chord.
* For $a\in\mathbb Z^M$ put $v(a)=\sum_i a_i(d_i-\omega)$. If $v(a)\ne0$ then $v(a)\cdot\omega\ne0$.

For the first property avoid finitely many lines through the specified directions. For the second, the scalar equation is $(\sum a_i d_i)\cdot\omega=\sum a_i$. Unless it holds identically, avoid this proper section of the sphere. If it holds identically then $v(a)=0$. Baire's theorem permits these choices along with the rank tests.

Assume a formal solution. After clearing fractional exponents all unknowns are Laurent series in a common root $\tau$ of $R^{-1/2}$. Among the nonzero $r$-row minors of the incident matrix choose one of least $\tau$-order and multiply the rows by the inverse of those $r$ columns. By Cramer's rule the incident matrix now has integral entries in $\mathbb C[[\tau]]$ and its constant matrix $B=(b_{ji})$ has rank $r$. The rows still vanish on the same formal graph, and one transformed row has nonzero differential over $\mathbb C((\tau))$.

Multiply each row by the smallest nonnegative power $\tau^{m_j}$ making its outgoing part integral. The rows become
$$
 B_j(\tau,y)=\tau^{m_j}\sum_i c_{ji}(\tau)e^{L_i(y)}
                           +\sum_{\ell\ge0}\tau^\ell P_{j\ell}(y),
                  \qquad c_{ji}(0)=b_{ji}.                          \tag{5}
$$
The polynomials $P_{j\ell}$ satisfy $\Delta P+2ik\omega\cdot\nabla P=0$, and $P_{j0}\ne0$ if $m_j>0$. All reductions are nonzero since the exponents (4) have distinct nonzero axial coefficients by the choice of $\omega$.

Restrict to a real plane containing $\omega$, chosen as in Section 3 of the common-wall proof to retain a nonzero differential and the top parts of $P_{j0}$ for $m_j>0$. In axial and transverse coordinates each such top part is a nonzero multiple of a pure transverse power, by the drift equation. In particular a line through zero on which such a polynomial vanishes must be axial. Also retain nonparallelism of all nonparallel chords of $S\cup\{\omega\}$ after orthogonal projection to the plane. This is possible because every chord has nonzero axial component. The determinant for two nonparallel chords vanishes only when the transverse unit vector is orthogonal to a particular nonzero transverse vector. For $n=2$ use the whole plane.

Choose linear coordinates $(X,Y)$ in the plane with $Y$ simple for a row and with every reduction nonzero on the $Y$-line as a series. As in the common-wall proof all rows have a common formal graph over $\mathbb C((\tau))[[X]]$. Weierstrass preparation gives monic polynomials in $Y$ over $\mathbb C[[\tau,X]]$ with a **joint** common root. To check the change of order for more than two rows, their gcd over the fraction field of $\mathbb C[[\tau,X]]$ has positive degree. Otherwise a Bézout identity would persist in $\mathbb C((\tau))((X))$, contradicting that root. Thus after embedding into $\mathbb C((X))((\tau))$ and passing to the algebraic closure they still have a joint root $Y_*$. Monicity makes its $\tau$-order nonnegative. Its constant coefficient $Y_0$ is zero or a Puiseux series in $X$ of positive order by reduction at $\tau=X=0$. Substitution in (5) is valid by first Taylor expanding at $Y_0$ as in the common-wall proof. Denote the resulting leading branch by $y_0=(X,Y_0)$.

### Excluding a straight leading branch

If $y_0$ lies on a complex line through zero and some $m_j>0$, that line must be axial by $P_{j0}(y_0)=0$. This axial case will be covered in the next paragraph. If all $m_j=0$, restrict (5) at $\tau=0$ to the line. The exponentials have rates given by the restrictions of $L_i$. Include zero as an additional rate for the polynomial term, corresponding to the point $\omega$. Equalities of rates correspond to projected chords perpendicular to the line. Any two such chords are parallel, and thus parallel before projection. All equal-rate pairs together number at most $s$, with no triple since three original sphere points cannot be collinear. A polynomial and exponentials with distinct nonzero linear rates are linearly independent in the sense that each exponential coefficient and the polynomial must vanish separately, by applying constant-coefficient differential operators. Thus every singleton nonzero rate forces a zero coefficient, each repeated nonzero rate allows one free coefficient and the rate zero allows at most one free incident coefficient if paired with $\omega$. All rows of $B$ lie in a space of dimension at most $s$, contrary to rank $r$.

### Excluding algebraic leading branches

Consider the remaining possibilities with $Y_0$ algebraic over $\mathbb C(X)$. This includes every case with some $m_j>0$, by $P_{j0}(X,Y_0)=0$. Take an integral basis of the free abelian group generated by the vectors $d_i-\omega$. Write $q$ for its rank and $v_i\in\mathbb Z^q$ for the coordinates of these vectors. Let $f_l$ be the corresponding basis linear forms multiplied by $ik$ and evaluated on $y_0$. Then
$$
             e^{L_i(y_0)}=Z^{v_i},\qquad Z_l=e^{f_l}.
$$
The $f_l$ are rationally independent. A nonzero integer combination has nonzero axial coefficient by our choice of ray, so it cannot vanish along a nonlinear branch or the axial line. Each $f_l$ is algebraic over $\mathbb C(X)$. By (3) the $Z_l$ are algebraically independent over $\mathbb C(X)$.

At least two of the sums $\sum_i b_{ji} Z^{v_i}$ are algebraically independent over $\mathbb C(X)$. Indeed take any two independent rows and eliminate to give them different leading monomials in a generic real weight order on this finite support. Their leading exponents are linearly independent since distinct $d_i-\omega,d_{i'}-\omega$ are nonparallel. Thus products of powers of the two sums have distinct leading exponents, and no polynomial relation is possible. Row elimination is invertible.

Yet at the common root $Y_*$ those sums are the reductions modulo positive $\tau$-orders of
$$
            -\tau^{-m_j}\sum_{\ell=0}^{m_j}\tau^\ell P_{j\ell}(X,Y_*).
$$
These values are integral in $\tau$ by (5). Any two of the polynomials in the one variable $Y$ before evaluation are algebraically dependent over $\mathbb C(X,\tau)$. Clear denominators of a relation in $\tau$ and remove the common power of $\tau$ from its coefficients. Reducing the resulting relation at $Y_*$ contradicts the independence just proved.

### Excluding a transcendental leading branch

Now $Y_0$ is transcendental over $\mathbb C(X)$ and all $m_j=0$. Use the same integral basis, $f_l$ and $Z_l$ as above. Rational independence still holds since the branch is nonlinear. Put $K=\mathbb C(X,Y_0)$. Since the $f_l$ belong to $K$, (3) implies
$$
                        \operatorname{trdeg}_K K(Z_1,\ldots,Z_q)
                                                                \ge q-1 . \tag{6}
$$
But $Z$ is a common zero of the nonzero Laurent polynomials
$$
                  Q_j(z)=\sum_i b_{ji} z^{v_i}+P_{j0}(X,Y_0)
                                     \in K[z_1^{\pm1},\ldots,z_q^{\pm1}] .
$$
Consequently the transcendence degree is exactly $q-1$. Reorder so that $Z_1,\ldots,Z_{q-1}$ are algebraically independent. The minimal polynomial of $Z_q$ over their rational function field, cleared of denominators and made primitive, gives a common nonunit Laurent factor $H$ of all the $Q_j$ by Gauss's lemma. Here $Z_q\ne0$.

Take an edge of the convex hull of the exponent support of $H$, using the whole segment for a one-dimensional hull. For any nonzero Laurent multiple of $H$ its support contains two points whose difference is parallel to this edge. To see this choose a real weight exposing that edge. The terms of maximal weight of the product are the product of the maximal-weight parts. Along each coset of the lattice line parallel to the edge, multiplication by the edge polynomial (after removing one monomial) is ordinary one-variable Laurent multiplication. At least one coset is nonempty for the other factor. Its two extreme terms survive and the width increases by the positive edge width.

Every nonzero linear combination of the $Q_j$ has support in $\{0,v_1,\ldots,v_M\}$. In this list there are at most $s$ pairs parallel to the selected edge. Indeed the corresponding differences map to nonzero parallel chords of $S\cup\{\omega\}$ under the linear map sending basis coordinates to the original real vectors. For each pair choose one of its nonzero endpoints. There is a nonzero combination of the $r>s$ rows annihilating all the chosen coefficients. It still has some incident coefficient by the rank of $B$, but its support has no pair in the required direction. This contradicts divisibility by $H$.

The formal test is therefore inconsistent in every case. The transfer at the start of Section 1 proves Theorem 2. $\square$

## 2. From patches to obstacles

First suppose $V$ is finite dimensional. If there were uncountably many distinct obstacles satisfying (1), select for each an ordered list of $r$ independent incident vectors satisfying it and record the tuple
$$
                      \big((c_j,F_D c_j)\big)_{j=1}^r .
$$
It lies in a fixed finite-dimensional space. We explain the argument in the [boundary chart proof, Section 1](countably-many-obstacles-with-two-patterns-in-a-finite-space.md) with these tuples in place of pattern pairs.

Choose an uncountable family of normal graphs $s'=g_D(p)$ in one sufficiently thin collar of a reference boundary. Choose an uncountable subfamily whose tuple affine hull $L$ has smallest dimension. Every uncountable subfamily spans $L$. As in that proof finite intersections of the exteriors are connected. For every member of a countable base of patches $O$ and every rational collar level $b$, consider the graphs strictly below $b$ on $\bar O$. If countable mark them all for removal. Otherwise select a finite affine basis of tuples from them. In the common exterior of the basis solids the corresponding affine combinations of their total fields have the incident coefficients and outgoing patterns prescribed by the tuple. Thus for every member of the family they equal its physical fields in the intersection with its exterior, by Rellich's lemma.

Where a graph over $O$ lies above $b$, these affine fields for its tuple vanish on that patch. The outgoing parts lie in a fixed finite-dimensional space on the common exterior, and each physical tuple has independent incident rows. Theorem 2 applies even though those rows vary. Choose countably many dense base points in $O$ at which the analytic function of Theorem 2 is not identically zero on the normal interval above $b$. This is possible by the identity theorem. At these points only countably many heights above $b$ occur. Mark the members attaining each such height if there are only countably many of them.

After all the countably many removals take two distinct survivors $A,B$. Wherever $g_A<g_B$, choose a neighborhood $O$ and level $b$ strictly between the graphs on $\bar O$. The survival of $A$ guarantees a basis below. At each selected dense base point the height of $B$ is attained uncountably often. Thus affine evaluation at that point of its wall vanishes on all of $L$, including the tuple of $A$. By continuity each field of $A$ vanishes on the whole upper graph over this strict inequality. The field vanishes also on its own wall. In the open region between these graphs it would be a Dirichlet eigenfunction, impossible by the thin collar Poincaré inequality in the cited proof. A nonzero incident mixture cannot decay at infinity, so no such field can vanish on a nonempty open set. Interchange $A,B$ if needed. This proves countability.

Finally exhaust a countably generated $V$ by increasing finite-dimensional spaces. A list of $r$ images in $V$ fits in one such space. This proves Theorem 1. $\square$

**What worked.** Keeping the incident matrix of full rank after passing to formal series allowed the rows to vary independently. Parallel chords are exactly the obstruction to the local statement. The same chord count controls equal rates on a straight branch and common factors on a nonlinear branch.

**Where it stops.** The moving-plane example only proves sharpness of Theorem 2. In particular it does not show sharpness of the countability threshold for bounded obstacles or exhibit an obstacle pair with identical data. The [checks](check_mixture_chords.py) test the chord counts, the moving hyperplanes and the common-factor argument on finite examples.
