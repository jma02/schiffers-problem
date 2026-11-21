# A strict frequency-delay ordering at nested one-wave collisions

Fix a plane wave \(d\), \(k>0\), and one attainable full far-field pattern
\(A\). For any realization \(D\), define the following scalar, using the
**frequency derivative**, not available from \(A\) alone. Take a sphere
\(S_R\) enclosing \(D\), let \(u=u_D(k)\) and \(v=\partial_k u_D(k)\), and set
\[
 L_R(D)=\int_{S_R}(v\,\partial_r\bar u-\bar u\,\partial_r v)\,ds
       =2k\int_{B_R\setminus\bar D}|u|^2\,dx .
\]
The identity uses Green's formula with the two homogeneous obstacle
conditions and the differentiated equation in [the crossing proof](frequency-crossing.md).
In particular this quantity is real. Compare two realizations on the
same sufficiently large sphere; **their difference** \(L_R(D)-L_R(D')\)
is independent of \(R\), since outside both obstacles the undifferentiated
fields agree. One may define an \(L\)-coordinate relative to any fixed
realization of \(A\); all comparisons below use only differences.

If two members of the fiber are strictly nested, say \(D_1\subsetneq D_2\),
then their fields agree on the whole connected exterior of \(D_2\).
Consequently
\[
             L_R(D_1)-L_R(D_2)
                   =2k\int_{D_2\setminus\bar D_1}|u_1|^2\,dx>0 .
\]
There is an open ball in the difference by regular openness, and
continuation prevents zero mass there. This strict ordering holds for
both boundary conditions, all dimensions and all frequencies.

In the difference of the surface formulas, only \(v_1-v_2\) and its
radial derivative are needed, paired with the already common \(u\).
They can be determined outside the enclosing sphere from
\(\partial_k A_1-\partial_k A_2\): the differentiated difference there
is an outgoing homogeneous solution by the zero-order collision, and
its full far field determines it. Thus this is a single **linear
functional of the difference of slopes** for fixed \(A\), not separate
knowledge of the interior energies. A numerically stable evaluation is
not asserted. For non-nested obstacles the volume identities subtract
positive energies from two different sides; this proof gives no sign.

## What the ordering does not imply

Within any fixed scalar-\(L\) level of a one-pattern fiber, no two distinct
members can contain one another. That antichain condition alone does
**not** imply countability (consider even ordinary translated equal-radius
balls as a geometric example). What *does* separate nested members is
the extra scalar itself; it cannot be read off from the common pattern
by regarding it as a tangential derivative.

**Worked:** the derivative obstruction has a strictly positive sign for a
nested collision and a volume interpretation outside the unknown
boundaries. **What failed:** the unconditional non-nested proof needs
the full slope or some other way to avoid signed-volume cancellation.
