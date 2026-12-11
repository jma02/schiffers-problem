# A common Helmholtz crossing cannot split when it contains a majority of the nodal branches

Fix one incident direction. For a finite Laurent host the [exact candidate graph](native-laurent-rival-graph.md) leaves open intervals of exceptional frequencies. Here is a local obstruction to such an interval ending, and a necessary alternative for an interval to exist. The local result applies to analytic families of two independent real solutions of the same planar equation. It uses the **nonzero** zeroth-order coefficient at a crossing.

## 1. Persistence of a crossing

Let \(u,v\) be jointly real analytic in a real parameter \(s\) and two spatial coordinates, and solve
\[
                    \Delta u+q u=\Delta v+q v=0
\]
with the same real analytic \(q\), nonzero at \((0,0)\). Assume the two real solutions at \(s=0\) are linearly independent on every spatial neighborhood. Write \(g\) for their local analytic gcd in **all three** variables. Suppose
\[
    n=\min\{\operatorname{ord}_0u(0,\cdot),\operatorname{ord}_0v(0,\cdot)\},
    \qquad m=\operatorname{ord}_0 g(0,\cdot)\ge2,\quad 2m>n .
\]
Then in a common neighborhood the real zero set of \(g\) on every nearby slice consists of \(m\) regular arcs through one common point, all analytically varying in \(s\), with pairwise distinct tangents. In particular an ordinary double saddle cannot reconnect the common arcs if either phase has spatial order two or three. If the divisor has order one the analytic implicit function theorem already applies.

### Normalize and assume a split

First assume \(m=n\). Take \(u\) of order \(n\). The factor \(u/g\) is a unit since its spatial order is zero. Thus \(v=uQ\) with \(Q\) analytic in all variables near the point. Complexify space using independent \(z=x+iy,w=x-iy\). The equation becomes \(u_{zw}+p u=0\) with \(p=q/4\). The first spatial term at \(s=0\) is a real harmonic homogeneous polynomial, with both pure coefficients of degree \(n\) nonzero. Choose a real analytic moving center by requiring \(\partial_z^{n-1}u=0\) there. The real implicit function theorem applies because its linear part at \(s=0\) is a nonzero multiple of \(z\). Conjugation also eliminates the \(w^{n-1}\) coefficient. After translation and separate nonzero analytic linear rescalings of \(z,w\), the pure degree \(n\) terms are \(z^n-w^n\). These complex changes preserve the form of the equation with a modified analytic coefficient \(p\) satisfying \(p_0=p(0,0,0)\ne0\). Subtract from \(v\) a parameter multiple of \(u\) so the pure \(z^n\) coefficient of \(v\) vanishes identically. This keeps the divisibility, equation and nontriviality.

If all lower pure coefficients of \(u\), including the constant, vanish identically, its spatial order stays \(n\) by the equation. In the original real coordinates about the moving center, divide \(u\) by the \(n\)-th power of the signed polar radius. The \(2n\) simple angular roots of the leading harmonic term yield exactly \(n\) analytic arcs by the implicit function theorem and opposite-ray identification. This proves the conclusion in that case.

Otherwise let \(\alpha>0\) be the minimum of \(\operatorname{ord}_s c_j/(n-j)\) over the nonzero lower axis coefficients \(c_j(s)\), including the constant. Take \(s=\tau^b\), \(r=\tau^a\), with \(a/b=\alpha\) in positive integers. Scale space by \(r\), divide \(u\) by \(r^n\), and divide \(v\) by the first nonzero power of \(\tau\) in its rescaled series. Denote the results by \(U,W\). They have power series in \(\tau\) with polynomial spatial coefficients. Indeed each mixed term follows by integrating the equation twice from the axes, at an extra cost of \(r^2\) in the rescaled equation. Divisibility stays valid with quotient in this same series ring: the first exponent in a product adds, since the coefficient ring is a domain.

The leading terms satisfy
\[
            U_0=A(z)-B(w),\qquad W_0=C(z)+D(w).
\]
Here \(A,B\) are monic of degree \(n\), with no degree \(n-1\) terms, and \(A(z)-B(w)\ne z^n-w^n\) by the scale choice. Write \(X=A(z)=B(w)\) in the quotient by \(U_0\). This quotient is free over \(\mathbb C[X]\) with basis \(z^i w^j,\ 0\le i,j<n\), by monic division in \(z,w\) separately. This is valid even if \(U_0\) is reducible. Since \(U_0\) divides \(W_0\), we have
\[
                       W_0=F(A(z))-F(B(w))
\]
for a polynomial \(F\). Indeed the only common elements of the two pure polynomial subrings in the quotient are polynomials in \(X\). Its degree \(N\) is at least two since \(W_0\ne0\) and its pure \(z^n\) coefficient is zero. Normalize its leading coefficient to one.

### The first forced mixed terms

Put \(L=2a\), and let \(J\) denote integration first from 0 to \(z\), then from 0 to \(w\). Through degree \(L\) in \(\tau\) write
\[
\begin{split}
 U &= A_\tau(z)-B_\tau(w)-\tau^L p_0 J U_0+O(\tau^{L+1}),\\
 W &= C_\tau(z)+D_\tau(w)-\tau^L p_0 J W_0+O(\tau^{L+1}).
\end{split}
\]
This follows directly from the scaled equation. The axis sums have polynomial coefficients with \(A_0=A,B_0=B\). There is a polynomial in a single argument with parameter coefficients \(F_\tau=F+O(\tau)\) such that modulo \(\tau^L\),
\[
               C_\tau+D_\tau= F_\tau(A_\tau)-F_\tau(B_\tau).
\]
To see this, subtract the right side using coefficients already chosen. The difference is divisible by \(A_\tau-B_\tau\) modulo \(\tau^L\), since \(W\) is divisible by \(U\). Its next nonzero coefficient below degree \(L\) is a sum of pure terms divisible by \(A-B\), so the same free-basis argument supplies the next coefficient of \(F_\tau\). Iterate. In the exact identity \(W=U(W/U)\), the quotient modulo \(\tau^L\) must therefore equal the polynomial divided difference of \(F_\tau\) at \(A_\tau,B_\tau\), by cancellation at successive coefficients. At degree zero this divided difference becomes \(F'(X)\) after reduction modulo \(U_0\).

Consequently the degree-\(L\) identity reduced modulo \(U_0\) requires **all mixed basis coefficients** of the following element to vanish, because \(p_0\ne0\) and all the remaining terms are pure in the quotient:
\[
 JW_0-F'(X)JU_0
 =w\bigg[\int_0^z F(A(t))\,dt-F'(X)\int_0^z A(t)\,dt\bigg]
 -z\bigg[\int_0^w F(B(t))\,dt-F'(X)\int_0^w B(t)\,dt\bigg].       \tag{1}
\]

Suppose \(A\) has highest nonconstant lower term \(c z^h\), \(1\le h\le n-2\). Give \(z\) weight 1 and \(X\) weight \(n\). In the reduction of \(\int_0^z A(t)^j dt\) the coefficient of \(z^{h+1}X^{j-1}\), for \(j\ge1\), equals
\[
             c j\left(\frac{1}{n(j-1)+h+1}-\frac{1}{nj+1}\right).
\]
Indeed this weight is just \(n-h\) below the top, so only one use of the lower term contributes, either in the integrand or via \(z^{nj+1}=z(X-cz^h-\cdots)^j\). Using a lower degree of \(F\) loses at least \(n\) in weight. The coefficient of \(z^{h+1}wX^{N-1}\) in (1) is thus
\[
 cN(n-h)\left(\frac{1}{(n(N-1)+h+1)(nN+1)}
                       -\frac{1}{(h+1)(n+1)}\right)\ne0.
\]
The other bracket cannot contribute because its \(z\) degree is one. This contradiction removes every nonconstant lower term of \(A\) and symmetrically of \(B\).

Finally for \(A=z^n+c,\ B=w^n+d\) the same calculation with \(h=0\) gives the displayed coefficient with \(c\) replaced by \(c-d\) for \(zwX^{N-1}\). Terms from degree \(N-1\) of \(F\) cancel between the two brackets since their top coefficients agree. Therefore \(c=d\), contradicting the scale choice. This proves persistence.

### One missing branch

Suppose \(m=n-1\ge2\), so \(u=g h\) with \(h\) of spatial order one at the base. Use the same centering and scaling of \(u\). If no lower coefficient appears, \(u\) has spatial order \(n\) at the center for all \(s\), and \(g,h\) have orders at most \(n-1,1\) there by nonvanishing derivatives. Both upper bounds are attained by additivity. The leading polynomial of \(g\) divides the leading harmonic polynomial of \(u\), so the same polar argument applies.

Otherwise scale \(g,h\) separately by their first nonzero powers of \(\tau\). Those exponents are at most \(a(n-1),a\) by the original spatial orders and their sum is \(an\), so both bounds are attained. In particular the scaled \(h\) begins with an affine linear factor of \(A(z)-B(w)\). Its zero line has the form \(w=\gamma z+\beta\) with \(\gamma^n=1\) by the top terms. Centering gives \(\beta=0\) by comparing degree \(n-1\). After rotating \(w\), the initial factor is a multiple of \(z-w\), and \(A=B\).

Straighten this one moving factor by substituting \(w\mapsto\phi(w,\tau)\), where the scaled \(h(w,\phi(w,\tau),\tau)\) is zero and \(\phi(w,0)=w\). The implicit expansion has polynomial coefficients in \(w\) by recursion using the nonzero constant derivative of the leading affine factor. The scaled \(h\) becomes \(z-w\) times a unit in the series ring. Thus now \(W\) is divisible by \(G=U/(z-w)\), and both equations still have the same form, since the substitution only multiplies the transformed potential by \(\partial_w\phi\). Its leading coefficient \(p_0\) remains nonzero. In particular through orders below \(L\), the axis polynomials satisfy \(A_\tau=B_\tau\) because \(U(z,z)=0\).

The new leading divisor \(G_0=(A(z)-A(w))/(z-w)\) enforces agreement on every ordered pair of **distinct** roots over a generic value \(X\) of \(A\). If a pure sum \(C(z)+D(w)\) vanishes on those pairs, it also vanishes on the diagonal, since there are at least three roots and for any two there is a third to compare with. Consequently it is divisible by \(A(z)-A(w)\), for example by monic division in \(w\) and testing the remainder at all \(n\) roots for generic \(z\). This proves the same leading formula for \(W_0\) and the same iterative construction of \(F_\tau\), using divisibility by \(G\) at each step. The quotient \(W/G\) below degree \(L\) is now \(z-w\) times the previous divided difference.

At degree \(L\), reduce the identity \(W=G(W/G)\) on the off-diagonal pairs. The term of degree \(L\) in \(G\) is that of \(U\) divided by \(z-w\), canceling the extra \(z-w\) in the quotient. Thus (1) still agrees with a pure sum on these pairs. As \(A=B\), (1) is antisymmetric under swapping \(z,w\). Antisymmetrizing the pure sum preserves agreement and makes both sides zero on the diagonal too. So the full mixed-coefficient test applies unchanged and contradicts splitting.

### More than half the branches

It remains to treat \(\ell=n-m\ge2\) with \(m>\ell\). Again factor \(u=g h_*\), with spatial orders \(m,\ell\), and proceed as in the one-missing-branch case through the scaling, without straightening. If \(u\) does not split, additivity of orders gives the conclusion as before. Otherwise \(U=G H\), where \(G,H\) are the separately normalized factors and their initial polynomials \(G_0,H_0\) have degrees \(m,\ell\), respectively. Indeed the initial exponents sum to \(an\) while bounded above by \(am,a\ell\), and hence both bounds are attained. We have \(G_0H_0=A(z)-B(w)\), with top homogeneous forms complementary products of the distinct lines \(w=\omega z,\ \omega^n=1\).

Over a generic value \(X=A(z)=B(w)\) use the \(n\) roots on either side as the two vertex sets of a bipartite graph. A pair forms an edge when \(G_0(z,w)=0\). Each vertex has degree \(m\) because \(G_0\) has degree \(m\) in either variable with constant leading coefficients and divides \(A-B\). Any two vertices on one side have a common neighbor by \(2m>n\). A pure sum zero on the edges is thus zero on the full fiber and divisible by \(A-B\). This proves the same construction of \(F_\tau\) through degrees below \(L\) using divisibility by \(G\). In detail \(W/G\) modulo \(\tau^L\) equals \(H\) times the polynomial divided difference. Hence \(W-U\) times that divided difference, meaning \(W-U\cdot F_\tau[A_\tau,B_\tau]\), is divisible by \(\tau^L G\). Its coefficient at degree \(L\) shows that (1) agrees with a pure sum on the edges. We now need only this restricted agreement.

Let \(h\ge1\) be the largest nonconstant exponent below \(n\) appearing in \(A,B\), and \(c,d\) the coefficients there (one may be zero). If neither has such an exponent, \(A-B=z^n-w^n+C\) with \(C\ne0\) is impossible: its two nonconstant factors have coprime leading homogeneous forms, so their first lower terms cannot cancel, and the first such change has degree at least \(\ell\). More precisely writing the top forms as \(G_m,H_\ell\), the first defect of degree \(e>0\) below the top gives
\[
                  G_{m-e}H_\ell + G_m H_{\ell-e},
\]
where negative subscripts designate zero. This cannot vanish by coprimeness unless both changed terms vanish. Thus \(h=n-e\ge\ell\). In case \(h=\ell\) we have \(e=m>\ell\), so \(H_\ell\) is proportional to \(c z^\ell-d w^\ell\), in particular \(cd\ne0\).

At large positive \(X=T^n\), the roots have asymptotics \(z=T\zeta+o(T), w=T\eta+o(T)\) indexed by \(n\)-th roots of unity \(\zeta,\eta\). The edge pairs are exactly those with \(\eta/\zeta\) in the fixed set \(\Lambda\) of \(m\) slopes of \(G_m\), since all other slopes give nonvanishing leading terms for \(G_0\), and degrees give equality. In the free-basis reduction of (1) the highest mixed weight, with \(z,w\) of weight one and \(X\) of weight \(n\), has terms
\[
              C_* (c z^{h+1}w-d z w^{h+1})X^{N-1}
\]
for the nonzero constant \(C_*\) calculated above. Indeed the still higher terms \(z w X^N\) cancel and the degree-\((N-1)\) correction in \(F\) loses \(n>n-h\) in weight. Subtract pure terms, divide by \(C_*T^{h+2+n(N-1)}\), and let \(T\) tend to infinity. The space of pure sums on the finite edge set is a closed linear space. Hence \(c\zeta^{h+1}\eta-d\zeta\eta^{h+1}\) is a pure sum there. Taking the Fourier coefficient of order \(h+2\) in \(\zeta\) along \(\eta=\omega\zeta\), this says that some constants \(a_0,b_0\) obey
\[
                     c\omega-d\omega^{h+1}=a_0+b_0\omega^{h+2}
                          \quad(\omega\in\Lambda).
\]
Multiply by \(\omega^{n-h-1}\) and use \(\omega^n=1\). The polynomial
\[
              c\omega^{n-h}-d-a_0\omega^{n-h-1}-b_0\omega
\]
is nonzero because \(n-h\ge2\) and at least one of \(c,d\) is nonzero. Its degree is at most \(n-h\le m\), so its \(m\) distinct roots require \(h=\ell\). In that case the omitted slopes solve \(\omega^\ell=c/d\); they are all \(n\)-th roots, so \(\ell\mid n\). The polynomial must be proportional to \((\omega^n-1)/(\omega^\ell-c/d)\), which has a nonzero coefficient at degree \(\ell\). But \(m=n-\ell\ge2\ell\) and \(\ell\ge2\), so degree \(\ell\) is absent from the displayed polynomial. This contradiction proves persistence in the remaining cases.

## 2. A necessary event below a bad frequency interval

Take a regular finite Laurent host with a negative tail, one fixed \(d\), and the joint native lift \(V(k,t)\) for \(t\in\mathbb C^*\). Use the gcd \(g\) of its real quadratures in frequency and space, after division by the known unit-rim zero. Local gcd representatives agree up to a unit by the [analytic gcd construction](../scratchpad/soft-frequency-divisor-audit.md). On a compact frequency band the residual spacetime divisor misses a whole collar of the unit rim, by the same proof as the [uniform collar argument](../scratchpad/analytic-inner-frequency-clearance.md). At a point on the rim a fresh factor would contribute a transverse real branch into the physical exterior, contradicting exterior frequency discreteness.

Suppose there is an open frequency interval of distinct matching rivals. Choose \(k_*\) in that interval avoiding the locally finite exterior exceptions, so all rivals are strictly buried. We may choose it so every eligible inner loop is carried by \(g\). Indeed, in finitely many compact analytic charts covering \(f^{-1}(D)\) on a closed subinterval, the cofactor pair after gcd removal is coprime. Its joint zero set has real dimension at most one by Weierstrass preparation. In compact subcharts it is globally subanalytic, so only finitely many \(k\) have a positive-dimensional cofactor fiber. The remaining isolated cofactor zeros cannot cover even a short open piece of a loop, and the divisor is closed. The [essential-cycle theorem](essential-cycles-and-optional-ovals.md) supplies at least one simple separating loop, generating a connected rival on its own.

**At some \(0<k\le k_*\) at least one of the following must occur**, with the marked parameters inside the unit rim in \(f^{-1}(D)\).

1. A point of the residual spacetime divisor meets a critical parameter of \(f\).
2. A divisor point has spatial order \(m\ge2\) and **both** real quadratures have spatial order at least \(2m\), hence at least four.
3. A simple closed regular analytic loop of this divisor, a limit of eligible loops, has an immersed physical image with tangential self-contact at distinct parameters. Here the inverse limit still maps the exterior conformally onto the complement of the limiting filled image in the sense explained below.

To prove the alternative assume the first two events absent. At every divisor point in the compact search region the preceding theorem or the implicit function theorem now gives analytic local transport of all branches, including persistent crossings. The spatial coefficient \(k^2|f'|^2\) is nonzero there. The two phases are independent on every open set by continuation and the traveling incident asymptotic. An eligible loop follows one analytic tangent through each crossing since \(f'\ne0\) and its physical wall is regular. Thus it continues locally in \(k\) as a simple regular analytic loop. More explicitly cover a traversal by finitely many branch charts, taking overlaps along ordinary arcs, and join the nearby arcs by local uniqueness there. At each crossing choose the continued branch with the original tangent. Simplicity and regular embeddedness of its projection persist under small \(C^1\) changes. The separating degree and orientation persist, so by the essential-cycle theorem these loops still generate rivals. Their physical boundaries stay strictly inside \(D\) for small changes.

Continue downward to the infimum of the frequencies reached in this way with strictly buried embedded projections. This infimum is positive by low-frequency Dirichlet uniqueness with common enclosure \(D\) (the intervening shell would carry an eigenfunction below the first Dirichlet eigenvalue of \(D^\circ\)). The parameter loops lie in the fixed compact \(f^{-1}(D)\), uniformly separated from the unit rim. Extract a Hausdorff limit along a sequence reaching the infimum. This limit is a simple analytic loop with local \(C^1\) convergence. For detail, in a small crossing chart centered at a limit point a nearby loop entering a smaller concentric chart must follow one full analytic branch through that chart, by tangent continuation. It cannot follow two branches there because they meet at the persistent crossing. Passing to a subsequence in a finite such cover fixes the branch choices. Ordinary charts are easier. The compact connected limit is therefore a regular one-manifold without boundary, with no multiple strands collapsing onto one another since each local branch is unique. It still winds once around zero.

The image is an immersion. A transverse self-intersection would persist in the approximants, so failure of embeddedness gives event 3. On the exterior of the limiting parameter loop, \(f\) is injective since any two distinct exterior points eventually belong to the approximating exteriors, where it is injective. Its image is the unbounded component off the limiting image curve: openness and injectivity preclude meeting a boundary image (approach its preimage from outside), and properness off that curve gives relative closedness. If the limiting projection is embedded, it is positively oriented by continuity of signed area and generates a matching connected solid contained in \(D\). Contact with the true rim would force the same solid by same-side contact, hence the original parameter rim by uniqueness of the exterior inverse, excluded by the uniform collar. Therefore it is strictly buried and local continuation extends below the infimum, a contradiction.

**Scope.** The argument rules out a generic saddle reconnection as an endpoint mechanism, even on an unmodified host. It does not exclude a higher-order singularity, a critical hit, or a projected pinch. At a critical parameter the forced term in (1) can disappear. When half or more of the branches are missing the graph on the polynomial fibers need not be connected, so the free-basis argument may fail. The argument also leaves isolated exceptional frequencies untouched.
