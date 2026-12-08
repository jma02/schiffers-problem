# Confocal quadric pockets and the incoming angular spectrum

This is a sound-soft result at one fixed \(k>0\), in every \(N\ge2\).
Let \(U=H_g+w\) in the connected exterior of an arbitrary bounded
admissible soft obstacle, where \(w\) is outgoing and
\(H_g(x)=\int_{S^{N-1}}e^{ikx\cdot d}g(d)\,dS(d)\) (distributional
pairing allowed). In particular \(g=\delta_d\) is one measured plane
wave. Use coordinates centred and rotated with the proposed quadrics:
translation of the origin just multiplies \(g\) by a smooth phase.

**Exclusion.** No single traveling plane wave can carry a bounded
Dirichlet discrepancy that is a solid ellipsoid or a shell between
two confocal ellipsoids, at any frequency. The shell can surround
part of the unknown solid, and either wall can be attached to it.
Semiaxes can be unequal or repeated in any dimension. More generally
all returning incoming densities for such a pocket are in an explicit
finite sum of smooth angular eigenspaces. No nonzero distribution
supported outside an open angular patch can occur. The reference
itself is not assumed to be an ellipsoid.

The proof below also shows that **every interior Dirichlet mode of a
solid ellipsoid** is an entire Herglotz wave with a smooth density.
The physical exclusion does not need that stronger extension and the
extension assertion is *not* true for shells. For context see the
[prior angular separation of true ellipsoids](../Schiffer_Ansh/scratchpad/soft-confocal-ellipsoid-all-k.md),
the [planar commuting-operator argument](../Schiffer_Ansh/scratchpad/free-chambers-separable-walls.md)
and Chesnel, Haddar, Li and Xiao, [Proposition 2.4](https://arxiv.org/html/2406.17527),
on spectra for a different inhomogeneous-medium problem. Here a single
Cartesian operator suffices without a separation/completeness assertion
about multiparameter radial functions.

## 1. Exact cancellation on the wall

Fix \(A=\operatorname{diag}(a_1,\ldots,a_N)\), \(t=|x|^2\),
\(K=A+tI-xx^\top\). Let \(L=-\operatorname{div}(K\nabla)\). Expanding
the squares gives \(L=-\sum_{i<j}R_{ij}^2-\sum_i a_i\partial_{ii}\),
where \(R_{ij}=x_i\partial_j-x_j\partial_i\); in particular it commutes
with \(\Delta\). For each nondegenerate real member of the confocal
pencil write
\[
 F_s(x)=x^\top(A+sI)^{-1}x-1,\qquad
                   K\nabla F_s=(t-s)\nabla F_s-F_s\nabla t .
\]
The identity follows from \(A(A+sI)^{-1}=I-s(A+sI)^{-1}\).
Taking a divergence gives
\(\operatorname{div}(K\nabla F_s)=(t-s)\Delta F_s-F_s\Delta t\).
Hence on \(F_s=0\) one has, for every smooth \(v\),
\[
                         L(F_s v)=-(t-s)\Delta(F_s v).             \tag{1}
\]
Every smooth zero-trace function on a regular patch factors there as
\(F_s v\), up to the patch from the chamber side. Thus a Helmholtz
solution zero on the patch has \(LU=0\) there too. Retaining just the
normal eigenvector of \(K\) without checking its divergence would
miss the first-derivative term in this assertion.

Let \(W\) be a solid ellipsoid or a smooth shell bounded by two levels
of this pencil. Every Dirichlet mode in \(E=\ker(-\Delta_W-k^2)\)
is smooth to these walls by elliptic regularity, even if the original
physical obstacle is merely \(C^2\) or touches a wall. Equation (1)
makes \(L\) preserve \(E\). It is symmetric there by integration by
parts. More generally the physical exclusion works on a bounded
Lipschitz chamber built from finitely many regular faces of the same
pencil (also principal-coordinate mirror planes), **if the physical
germ is smooth with all derivatives up to its closure**. All iterates
then have zero traces on the faces and belong to the Dirichlet
eigenspace by the Lipschitz trace theorem; apply the argument on their
finite invariant span. On a principal plane the zero Helmholtz germ
has an odd reflection by Cauchy uniqueness, and \(L\) respects parity.
For nonsmooth attached corners we do not assume this extra regularity.

Set \(R=\sup_{x\in W}|x|\). On either finite invariant space all
eigenvalues of \(L\) lie in
\[
       J=[k^2\min a_i,\ k^2(\max a_i+R^2)] .                      \tag{2}
\]
Indeed \(\int|\nabla v|^2=k^2\int |v|^2\) and the Rayleigh numerator
for \(L\) is \(\int\nabla\bar v\cdot K\nabla v\); the eigenvalues of
\(tI-xx^\top\) lie between zero and \(t\). A polynomial \(P\), with
all roots in \(J\), therefore kills \(U\) on \(W\). Unique continuation
of \(P(L)U\) in the actual connected exterior gives the same identity
near infinity. No passage through the core of a shell is needed.

Define \({\cal A}=-\Delta_S+k^2 d^\top A d\) on the unit sphere.
Rotation invariance of the exponential kernel and angular integration
by parts give \(L H_g=H_{{\cal A}g}\), including distributions. Each
fixed derivative word in rotations/translations preserves outgoing
far germs, by moving the derivatives onto a compact equivalent source.
Thus the *entire* field \(H_{P({\cal A})g}\) agrees at infinity with
the outgoing field \(-P(L)w\). An entire outgoing Helmholtz solution
is zero, and Fourier injectivity on the frequency sphere gives
\(P({\cal A})g=0\). Elliptic regularity and the self-adjoint spectral
resolution put \(g\) in the sum of the \({\cal A}\) eigenspaces in
\(J\). Its density is real analytic by analytic elliptic regularity
(complex values allowed). In particular a point mass is impossible.
This also follows directly from [the local rank test](soft-pocket-angular-rank.md).

## 2. Why every solid-ellipsoid mode actually has a smooth incoming density

For a solid ellipsoid choose \(B=(A+sI)^{1/2}>0\); points on its
boundary are \(B\eta\), \(|\eta|=1\). The angular trace operator
\[
 (T_s f)(\eta)=\int_{S^{N-1}} e^{ik\eta^\top B\omega} f(\omega)\,dS(\omega)
\]
is normal: \(T_sT_s^*\) and \(T_s^*T_s\) have the same kernel, the
integral of \(e^{ik(\eta-\zeta)^\top B\omega}\), real by antipodal
symmetry. Also \({\cal A}T_s=T_s{\cal A}\). To check this on the
kernel put \(z=\eta^\top B\omega\). Applying \(-\Delta_{S,\eta}\)
multiplies it by \(ik(N-1)z+k^2(|B\omega|^2-z^2)\). After adding
\(k^2\eta^\top A\eta\) the result is symmetric in \(\eta,\omega\)
since \(B^2=A+sI\). This calculation works on every positive level
with the **same** \({\cal A}\).

For any \(v\in E\) define the smooth angular charge
\(\rho(\eta)=|\det B|\,|B^{-1}\eta|\,\partial_\nu v(B\eta)\).
Green's identity with any entire incident plane wave, of either sign,
gives \(T_s^*\rho=0\) because \(v=0\) on the boundary. Normality gives
\(\rho\in\ker T_s\).

The completeness step requires no choice of a separated radial basis.
The map
\[
 E\longrightarrow\ker T_s,\quad v\longmapsto\rho
\]
is injective by boundary Cauchy uniqueness. Conversely
\(\ker T_s\ni f\mapsto H_f|_W\in E\) is injective: vanishing on an
open set implies the entire Herglotz wave vanishes, hence \(f=0\).
These are complex linear maps, use \(E\) complexified. Since \(E\)
is finite dimensional, the two injections imply equality of dimensions
and surjectivity of the second map. Thus **every** \(v\in E\) is a
smooth-density Herglotz wave: initially \(f\in L^2\), but
\(H_{({\cal A}-\lambda)f}=0\) on \(W\) for an \(L\)-eigenvector,
so \(({\cal A}-\lambda)f=0\) by entire continuation. Sum over the
finite spectrum, or apply (2) to its characteristic polynomial.
The exponential integral extends holomorphically to \(\mathbb C^N\)
and decays as \(O(|x|^{-(N-1)/2})\) in real directions at infinity.
This avoids any question of branch points in ellipsoidal coordinates.
It does not extend shell modes through their focal set. For example,
in \(N=3\), \(\sin(k(r-a))/r\) is a genuine shell mode on
\(a<r<a+\pi/k\) and has a nonremovable pole if \(\sin(ka)\ne0\).

## 3. Sharp distinction from a coherent illumination

In any prescribed pencil, take the strictly positive real normalised
ground state \(f_0\) of \({\cal A}\) (simple by the elliptic ground-state
theorem on the connected sphere). It is even under the antipodal map.
Each \(T_s\) preserves its one-dimensional space, so
\[
                         H_{f_0}(B\eta)=c(s) f_0(\eta).
\]
The scalar is real and continuous at positive-definite levels. Test
on the end of any principal axis \(B e_i=r e_i\). By stationary phase
on the sphere, as \(r\to\infty\),
\[
 H_{f_0}(r e_i)=C_{N,k} r^{-(N-1)/2} f_0(e_i)
       \cos(kr-\pi(N-1)/4)+O(r^{-(N+1)/2}),\quad C_{N,k}>0 .
\]
The signs therefore alternate on a sequence of radii. For infinitely
many distinct levels \(s=r^2-a_i\) the **whole ellipsoid** is a nodal
wall of this one fixed entire field. As physical soft solids those
strictly nested ellipsoids all scatter **zero** for that same smooth
positive angular density. This example works for a triaxial pencil
with no continuous rotational symmetry, at any \(k\). It is not
equality of a single plane-wave column (or of every column in a sum).

**Worked:** the Cartesian wall identity and the normal angular trace
give a finite incoming angular space without a nested-domain size
hypothesis, focal continuation, or any extra waves. The condition is
genuinely about the illumination: the same confocal geometry supports
exact coherent nonuniqueness. **What failed / remains:** requiring the
whole *shell eigenfunction* to be entire is false. Generic
nonconfocal walls need not preserve \(L\), and neither this exclusion
nor the local Gram test proves one-wave uniqueness for arbitrary
sound-soft obstacles.
