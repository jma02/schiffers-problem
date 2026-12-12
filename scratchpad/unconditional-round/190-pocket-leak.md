# How much of a second obstacle's discrepancy must lie beyond the native disk?

Let \(A\) be a planar sound-soft solid in a disk of radius \(a/k\), and let \(B\) reproduce its complex far field for the same prescribed traveling plane. The solids have connected exteriors and one-sided \(C^{1,\mathrm{Dini}}\) walls. A pocket is a bounded connected component of \(\mathbb R^2\setminus(A\cup B)\). If \(A\not\subset B\), the following restrictions hold.

* For \(a\le j_{1,1}\), at least one pocket extends beyond the native disk. Thus when the joint exterior is connected, every rival contains \(A\). In particular there is no proper submatch of \(A\) in this radius range.
* For \(a\le j_{0,1}\), every nonzero real quadrature of the rival reaches an exterior pocket on which it is linearly independent of the two native quadratures. If there is just one pocket, the four real quadratures are independent there.
* At \(a=2.30\), the two discrepancy chambers of a nonnested pair overlap outside the native disk on more than \(19.7170/k^2\) of area. At least \(18128/77905>0.2326\) of the squared norm of some real quadrature on the rival chamber lies in this exterior overlap. Every real quadrature has exterior squared norm at least \(6489/47828089\) times its total squared norm there. These are necessary conditions even for rough-shaped pockets with multiple apertures. [Rational checks](190-pocket-leak.py) · [Five-mode enclosure](186-list-two.md)

## Which chambers and pockets contribute

Scale to \(k=1\) and center the disk at zero. Let \(O\) be the unbounded joint exterior. Choose a point of \(\operatorname{int}A\setminus B\) at which the rival field \(U_B\) is nonzero. Its component \(V\) of \(\{U_B\ne0\}\) in the exterior of \(B\) lies behind \(O\). In fact \(U_B\) vanishes on every point of \(\partial O\) in its fluid by continuity of the common outer field and the Dirichlet condition of \(A\). The chamber is bounded. Its two quadratures are independent Dirichlet eigenfunctions at one, and its simple positive ground state lies strictly below one. Except for wall sets of area zero, \(V\) is covered by the exclusive material of \(A\) and common pockets. In particular its entire outside-disk mass lies in pockets. [Chamber construction](../one-chamber-nested-reduction.md)

If \(V\subset B_a\) up to null sets, its two zero-extended quadratures belong to \(H^1_0(B_a)\), since the disk has Lipschitz boundary. For \(a<j_{1,1}\), the disk has at most one Dirichlet eigenvalue through one. At equality, some nonzero linear combination orthogonal to the disk ground has Rayleigh quotient exactly one. It must be a disk eigenfunction. The dipole disk modes extend to entire Helmholtz solutions that decay at infinity. Equality on \(V\) would extend to the connected exterior of \(B\), contradicting the nondecaying cosine part of the physical quadrature. This proves the first assertion including the endpoint.

For a pocket \(P\) write \(X_A(P),X_B(P)\) for the two real phase spaces restricted there. Any common real germ has two physical expressions. At a boundary point of \(P\) at least one expression belongs to a sound-soft wall, so the common function has zero trace. Fix any nonzero real quadrature \(w\) of \(U_B\). Pick its nodal domain \(D\) through a point of \(V\cap(\operatorname{int}A\setminus B)\) with \(w\ne0\). It cannot enter a pocket on which \(w\in X_A(P)\), because that restriction vanishes on the whole pocket frontier. If \(D\) lay within the disk, its signed ground state at one would contradict disk domain monotonicity for \(a<j_{0,1}\). At equality it would be the radial disk ground state, again impossible by continuation and decay. Thus some exterior pocket rejects that particular real quadrature. The same argument gives the area bound \(\pi(j_{0,1}^2-a^2)\) on the portion of this nodal domain in rejecting pockets outside the disk. [Common-germ trace](../../Schiffer_Ansh/scratchpad/incompatible-pocket-index.md)

More generally \(w\) changes sign in \(V\) by orthogonality to the simple ground state. Its positive and negative sets each have area at least \(v=\pi j_{0,1}^2\), by Dirichlet restriction to one nodal domain of each sign and Faber–Krahn. Each sign therefore occupies at least \(v-\pi a^2\) in exterior pockets, and together they occupy at least \(2v-\pi a^2\) there. At \(a=2.30\) these quantities exceed \(1.549\) and \(19.7170\), respectively. The per-sign estimate counts all pockets meeting \(V\).

In the five-mode polygon of the 2.30 result, **each** field of a nonnested pair has exactly one nonzero chamber behind \(O\). Existence uses the relevant exclusive protrusion. Two such chambers for one field would lie in the polygon, whose outside is connected and belongs to \(O\), and give six modes by zero extension. Almost all of every pocket consequently belongs to both discrepancy chambers, by analyticity and the barrier \(\partial O\). Their intersection is contained in the pockets. Each pocket has unequal real two-planes, since equality would confine a whole chamber there while the chamber through the protrusion is disjoint. This places the area and mass bounds in the actual overlap of incompatible determinations. Earlier sixth-eigenvalue overlap bounds give a positive volume depending on the enclosing domain. [Overlap theorem](../../finite-list/finite_list.tex) · [Pocket index](../../Schiffer_Ansh/scratchpad/incompatible-pocket-index.md)

## A test on one native field that also detects a containing rival

For each direction \(\theta\), let \(s(\theta)\) be the largest \(r\ge a\) where \(U_A(r,\theta)=0\) and the real Jacobian of its two quadratures has rank at most one. Set \(s=a\) if there is no such exterior point. Equivalently use the supremum over \(r>a\) together with the baseline \(a\). The field is analytic outside the disk and nonzero far away, so \(s\) is bounded and measurable. For instance, on each closed annulus strictly beyond the disk the qualifying set is compact and has compact angular projection. Define
\[
                     S_A=\tfrac12\int_0^{2\pi}(s(\theta)^2-a^2)\,d\theta .
\]
For \(a\le j_{1,1}\), **every distinct matching rival requires**
\[
                          S_A\ \ge\ 2\pi j_{0,1}^2-\pi a^2+|A| .
\]
Thus a strict reverse inequality certifies uniqueness against unrestricted rivals from the native field outside its enclosing disk and its material area. Restoring physical area multiplies each dimensionless area by \(k^{-2}\). When \(a=2.30\) the required exterior area exceeds \(19.7170+|A|\).

Indeed the no-pocket result excludes a proper \(B\subset A\). The native field therefore has a bounded chamber through \(\operatorname{int}B\setminus A\), behind \(O\). Its part inside the disk has area at most \(\pi a^2-|A|\). On every ray through any point of the chamber beyond the native disk there is a last point of \(B\) at least as far out. Otherwise the point could reach infinity along that ray in the common fluid, or the ray would still be inside the bounded solid. The last point is on an exposed \(B\)-wall. A small fluid-side chart there is in \(O\), since it is connected, misses \(A\), and meets the outward ray. Consequently the native field and its tangential derivative vanish there, giving the defining rank condition. The chamber's exterior area is bounded above by \(S_A\). Applying the two-sign area bound to this native chamber proves the criterion. The argument also applies without a radius hypothesis if the putative rival is known not to be a subset of \(A\). There is also a path-based version using the measured far field and a specified native disk alone. Let \(T\) be the union of the bounded components of \(\{r>a:U_A\ne0\}\). The field on this known exterior is determined by the far field. Each component meeting the native discrepancy chamber lies wholly in it, because a nonzero path outside the disk is a path in the physical native exterior. Thus \(|T|\ge 2\pi j_{0,1}^2-\pi a^2+|A|\) is also necessary. The material area may be dropped if unknown. Even when this lower bound is nonpositive, \(T\ne\varnothing\) is necessary through \(a=j_{1,1}\) by the dipole endpoint argument applied to the native chamber. The accessible nonzero component of the full native exterior was used previously to classify larger regular closed generators. This criterion only uses the exterior of the specified disk. A uniform bound sufficient for all native obstacles at 2.30 is open. [Full native chamber classification](../one-chamber-nested-reduction.md)

## A radial comparison for the exterior squared norm

Write \(X=\operatorname{span}_{\mathbb R}(\Re U_B,\Im U_B)|_V\). Every \(w\in X\), extended by zero, has \(\int|\nabla w|^2=\int w^2\). Choose \(q>0\), \(t>a\), and put \(E=t^2/a^2\). Split into angular orders \(n\) on the exterior of \(B_a\). For \(n=0\), completing the square \(|f'+qf|^2\) in radial measure \(r\,dr\) bounds \(\int_a^\infty (|f'|^2+q^2|f|^2)r\,dr\) below by \(aq|f(a)|^2\). For \(|n|\ge1\), put \(g=\sqrt r f\). The exterior gradient energy plus \(q^2\) mass becomes
\[
 \int_a^\infty\Big(|g'|^2+(q^2+(n^2-1/4)/r^2)|g|^2\Big)\,dr+|g(a)|^2/(2a)
 \ \ge\ (aq+1/2)|f(a)|^2 .
\]
These inequalities extend by density from compact smooth functions. Thus adding \(q^2\) times the exterior mass to the full energy gives a lower bound by the disk gradient form with angular Robin rim coefficients \(p_0=aq\), \(p_n=aq+1/2\) for \(|n|\ge1\), in measure \(d\theta\).

If \(t<j_{0,1}\) and \(tJ'_0(t)+p_0J_0(t)>0\), all interior angular sectors have first Robin eigenvalue at least \(E\). Indeed the positive radial solution \(J_0(tr/a)\) gives the radial ground-state transform with a nonnegative spare rim term. All other orders add positive angular energy and a larger rim term. Consequently
\[
    \frac{\int_{V\setminus B_a} w^2}{\int_V w^2}
           \ \ge\ \frac{E-1}{E+q^2} \qquad (0\ne w\in X).
\]
If instead \(t<j_{1,1}\) and \(tJ'_1(t)+p_1J_1(t)>0\), use \(J_1(tr/a)\) for the first angular sector. Higher orders have a larger angular form. The second radial Robin eigenvalue is at least the second radial Neumann eigenvalue \(j_{1,1}^2/a^2>E\). Hence the same mass bound holds on the subspace of \(X\) whose disk restrictions are orthogonal to the first radial Robin mode. This subspace has codimension at most one. The argument works for every \(a<j_{1,1}\) by choosing \(a<t<j_{1,1}\) and sufficiently large \(q\). The three-dimensional span obtained by adjoining the chamber ground has energy at most its squared norm, so the second comparison gives a subspace of dimension at least two there. [Disk Bessel recurrences](https://dlmf.nist.gov/10.6) · [Positive zeros](https://dlmf.nist.gov/10.21.i)

At \(a=23/10\), the first test with \((t,q)=(467/200,15)\) yields the stated all-phase fraction. The angular test with \((t,q)=(57/20,7/8)\) gives the larger one-phase fraction. Run the rational checks from the repository root.

```sh
python3 -IB scratchpad/unconditional-round/190-pocket-leak.py
```

## Why a nested doublet can spend exactly three modes under another illumination

Take the single regular cylindrical illumination \(J_1(r)e^{i\theta}\), a smooth-density Herglotz wave. For the sound-soft disk of radius \(s=1/10\) the total field is
\[
 e^{i\theta}\big[J_1(r)-J_1(s)H^{(1)}_1(r)/H^{(1)}_1(s)\big].
\]
It is a constant multiple of \(e^{i\theta}[J_1(r)Y_1(s)-Y_1(r)J_1(s)]\). The verifier brackets a zero \(R\in(3.8,4)\) by sign. The disk of radius \(R\) therefore gives exactly the same scattered wave in its exterior. Its discrepancy annulus has two independent real phase modes at one and a strictly lower ground state. The enclosing disk of radius four has exactly three eigenvalues through one, by consecutive-order interlacing and the rational endpoint signs. Thus the annulus spends exactly three modes. Both solids and this annulus fit strictly inside the 2.30 polygon. The nondecaying traveling-plane input is essential to any proposed six-mode cost for an arbitrary nested pair. The example is a comparison of illuminations and leaves that traveling-plane question open. [Related Herglotz shell construction](../../Schiffer_Ansh/scratchpad/soft-fixed-core-shell-modes.md)
