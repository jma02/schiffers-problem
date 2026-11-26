# Far-field intensity detects a third tangent direction from one hard wave in 3D

For one full complex far-field pattern \(A(\omega,d)\), put
\(T_d=(d\times\omega)\cdot\nabla_S\). If
\[
                           T_d |A(\cdot,d)|^2\not\equiv0,
\]
then for any fixed hard reference producing \(A\), **one more generic
plane wave excludes every protruding hard rival** at the same frequency.
Thus in this data-defined case two waves suffice for greatest-element
recovery in 3D, instead of the three in [the normal-probe result](outer-recovery.md).
For a reference having no analytic boundary patch this is full uniqueness
against arbitrary rivals. Nonaxial *phase* alone is not the condition.

## A Lie bracket with a measurable asymptotic

Put \(Z=\nabla u/(ik e^{ikx\cdot d}),\ X=\Re Z,\ Y=\Im Z\).
On any exposed Neumann surface, \(X,Y\) are tangent and their Lie
bracket \([X,Y]=(DY)X-(DX)Y\) is tangent too (differentiate a \(C^2\)
defining function). Consequently \(J=(X\times Y)\cdot[X,Y]=0\) on it.
For a fixed ray \(\omega\) and \(\tau=\omega\cdot d\),
\[
  \lim_{r\to\infty} r^3 J(r\omega)
            =(\tau-1)\Re(\bar A\,T_d A)
            =\tfrac12(\tau-1)T_d|A|^2.                 \tag{1}
\]
In particular \(J\) is a nontrivial real-analytic scalar in the connected
physical exterior under the stated data condition. The countable
regular-zero-patch enumeration and mixed reciprocity dipole test in
`outer-recovery.md` apply with this \(J\) in place of the multiwave
determinant. Only the *first* wave was used to construct \(J\).

Here are details of the leading-order cancellation. Use
\(\eta=e^{ikr(1-\tau)},\ C=\eta A,\ E=\eta(ik)^{-1}\nabla_S A\).
The outgoing expansion to two orders gives
\[
       Z=d+r^{-1} C\omega+r^{-2}(E+B\omega)+O(r^{-3})
\]
for a bounded oscillating radial coefficient \(B\). The expansion
with the derivatives used here follows by Taylor expansion of the
3D outgoing kernel in the Green formula on a fixed enclosing sphere;
one may differentiate the kernel first, not a bare big-O estimate.
In \([X,Y]=\Im[(DZ)\bar Z]\) the order \(r^{-1}\) term is
\(k(\tau-1)\Re C\,\omega/r\). Modulo \(\operatorname{span}(d,\omega)\)
the order \(r^{-2}\) term is \(k(\tau-1)\Re E/r^2\): it is the phase
derivative of \(E/r^2\) along \(d\). Differentiation of \(\omega\) along
\(d\) stays in that span; differentiating the leading amplitude contributes
only radially at this order. Contracting \(DZ\) with the \(O(r^{-1})\)
part of \(\bar Z\) also contributes radially to this order.

The leading part of \(X\times Y\) is \(\Im C(d\times\omega)/r\).
At order \(r^{-2}\) its part that can pair with the leading radial
bracket is \(d\times\Im E\). The order \(r^{-2}\) term of \(J\) vanishes.
Writing \(n=d\times\omega\), the two \(r^{-3}\) contributions sum to
\[
 k(\tau-1)\big[\Im C\,\Re(n\cdot E)-\Re C\,\Im(n\cdot E)\big].
\]
The oscillating phase cancels between \(C\) and \(E\), giving (1).
This controls failure of tangency on *open sets* near some rays; it
does not say \(J\) cannot vanish on a closed surface deeper in the field.

## Check against the actual gradients and Hessians

`bracket_probe.py` evaluates the two sides by different operations.
For a finite source expansion it differentiates each Green function in
Cartesian coordinates to second order on the left, but differentiates
only the far-field sum in azimuth on the right. It first checks two
exact outgoing point-source controls. A single displaced point source
has azimuthal phase but constant intensity; despite this phase variation
the Frobenius determinant vanishes (the total field is symmetric about
a translated axis). Interference of two sources produces a nonzero limit.
These controls are not obstacle solutions.

For a physical diagnostic it fits the homogeneous Neumann condition on
two separated radius-0.65 spheres with centers at \((\pm1.2,0,0)\),
\(k=1.4,\ d=e_3\), by outgoing sources inside them. Refining from 64 to
144 sources per sphere reduces the *held-out* maximum normal residual,
divided by \(k\), from \(9.94\cdot10^{-3}\) to \(5.90\cdot10^{-4}\).
The predicted limit on \(\omega=(1/2,1/2,1/\sqrt2)\) changes from
\(-0.00064246\) to \(-0.00064257\). At the finer resolution the directly
computed \(r^3J\) is \(-0.00067097\) at \(r=500\) and \(-0.00064395\)
at \(r=10000\). At \(r=2500\) the relative deviation was still 0.89%;
the small limiting coefficient delays convergence. This collocation
calculation illustrates the criterion, not a verified error bound on
the exact two-sphere far field.

**Worked:** an azimuthal derivative of the measured *intensity* detects
when the Lie bracket supplies a nontrivial scalar wall test from a
single 3D wave. **What failed:** the leading radial terms alone give
zero determinant, and azimuthal phase without intensity variation is
insufficient. A vanishing right side in (1) is inconclusive; it is not
a proof that the bracket vanishes throughout the exterior.
