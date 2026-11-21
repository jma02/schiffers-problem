# A one-wave collision must break to first order in frequency

Fix two *distinct* admissible obstacles, the same given boundary type,
and the same incident direction. Write \(F(k)\) for the difference of
the two full complex far-field patterns, as a function with values in
\(C(S^{N-1})\). In every dimension in the PDF and for either boundary
condition,
\[
                         F(k_0)=0 \quad\Longrightarrow\quad F'(k_0)\ne0
                         \qquad(k_0>0).
\]
Consequently the pair of full patterns \((u_\infty,\partial_k u_\infty)\)
at a single \(k_0,d\) identifies the obstacle without any size or shape
restriction. **The frequency derivative is additional data**: it is
not given in Problem 1. The implication above, however, is a necessary
condition on *every hypothetical counterexample* to Problem 1.

## Proof

1. The total and scattered solutions for a fixed smooth obstacle are
   differentiable in \(k\) on compact exterior sets up to its boundary.
   For instance truncate by a sphere and impose its exact outgoing
   Dirichlet-to-Neumann map. Near \(k_0>0\) this map is analytic
   \(H^{1/2}\to H^{-1/2}\): its spherical-harmonic multipliers are
   logarithmic derivatives of outgoing Hankel functions, with no poles on
   the positive real axis; the large-order asymptotics are locally uniform
   in \(k\). The variational inverse is locally analytic by invertibility
   at \(k_0\). Boundary regularity on the original \(C^2\) obstacle gives
   bounded continuous first spatial derivatives locally for the solution
   and its \(k\)-derivative (differentiate the equation and use local
   \(W^{2,p}\) estimates). No differentiability of a *comparison domain*
   is involved.
2. If \(F(k_0)=0\), Rellich gives equality of total fields in the
   unbounded common exterior \(G\). Suppose also \(F'(k_0)=0\).
   Outside a fixed enclosing sphere write the **scattered difference** as
   the outgoing Dirichlet solution operator \(P(k)\) applied to its trace
   \(f(k)\) there. Since \(f(k_0)=0\), its derivative is
   \(P(k_0)f'(k_0)\), NOT an outgoing field with an extra \(ir e^{ikr}\)
   far term. The same product rule for the far-field map of the sphere
   shows that this outgoing solution has far field \(F'(k_0)=0\).
   By Rellich it vanishes outside the sphere. In \(G\) the differentiated
   difference solves homogeneous Helmholtz because its source is the
   undifferentiated difference, already zero there. Continuation gives
   equality of the two total-field derivatives throughout \(G\).
3. Let \(\Omega\) be a nonempty discrepancy component in \(E_2\), after
   relabeling as in [the comparison argument](angular-obstruction.md).
   Put \(u=u_2(k_0)\), \(v=\partial_k u_2(k_0)\). Both obey the same
   homogeneous boundary condition on the relevant patches of
   \(\partial\Omega\): on \(\partial D_2\) differentiate the fixed boundary
   condition; on exposed \(\partial D_1\) use the two equalities from \(G\).
   In \(\Omega\) the equations are
   \[
     (-\Delta-k_0^2)u=0,\qquad (-\Delta-k_0^2)v=2k_0u .
   \]
   Testing the second against \(u\) gives
   \(a(v,u)=2k_0\int_\Omega |u|^2\), where
   \(a(f,g)=\int_\Omega(\nabla f\cdot\nabla\bar g-k_0^2 f\bar g)\).
   Testing the first against \(v\) gives \(a(u,v)=0\).
   For Dirichlet these are \(H^1_0(\Omega)\) tests by truncation. For
   Neumann use the collar cutoff of step 2 in `angular-obstruction.md`,
   first on the smooth exposed patches and then taking the cutoff to one.
   The normal derivatives of **both** fields tend uniformly to zero at
   \(\partial D_2\); the additional volume source is bounded. This
   avoids assuming compactness, or even Lipschitz regularity, for a
   Neumann Laplacian on the discrepancy. Hermitian symmetry now forces
   \(u=0\) in \(\Omega\), contrary to continuation into the connected
   exterior \(E_2\) and the nondecaying incident plane wave at infinity.

For this fixed pair, \(\|F(k_0+h)\|_\infty/|h|\to\|F'(k_0)\|_\infty>0\).
The bad frequencies have no accumulation point in \((0,\infty)\).
Neither the slope nor the separation from the next bad frequency is
uniform over all competing obstacles.

## Fixed-frequency consequence, and where the extra information entered

Scale both hypothetical rivals about a common origin. With the PDF
normalization and \(p=(N-1)/2\),
\(A_{tD}(k,d)=t^p A_D(tk,d)\). Thus a collision breaks linearly under
**common dilation of the two obstacles** at fixed \(k\). In contrast,
translating both is invisible to their *difference*: it just multiplies
both patterns by the same phase. A rotation changes the incident direction
in their body frames but does not change the eigenvalue \(k^2\).

In particular, writing \(q=kd\), differentiation of \(e^{ix\cdot q}\)
along the momentum sphere gives a homogeneous Helmholtz solution. The
same is true of higher angular derivatives along that sphere. There is
no source \(2k_0u\) and no positive mass in the test identity. Thus neither
angular analyticity nor reciprocity supplies the missing *radial* datum.
Using \(x\cdot\nabla u\) would produce the desired commutator source, but
it does not respect the boundary condition on the two obstacles in general.

## Independent resonance control

`radial_crossing.py` uses the two dipole-matched spheres of experiment 1.
This illumination is a regular spherical Bessel mode, **not a plane wave**.
At their exact coefficient match one can both differentiate the
coefficient difference and independently evaluate the shell integral.
For the inner sphere's radial total field \(g(r,k)\) the ODE gives
\[
  [r^2(\partial_k g'\,\bar g-\partial_k g\,\bar g')]_a^b
                    =-2k\int_a^b r^2 |g|^2\,dr .
\]
The prime inside the bracket denotes a spatial radial derivative. At
\(k=1\) the computed coefficient-slope magnitudes are 3.644546 (soft)
and 4.746691 (hard). A refined centered difference for the boundary
flux agrees with independent quadrature of the right side to
\(1.6\cdot10^{-8}\) and \(3.4\cdot10^{-8}\), respectively. Rotating the
dipole anywhere inside its degree-one multiplet, by contrast, changes
neither coefficient. This tests the radial/tangential distinction on
a genuine exact channel collision rather than on close floating-point
plane-wave data.

**Worked:** a first-order frequency tangency at a collision is impossible
even on a rough Neumann discrepancy. **What failed:** fixed-frequency
angular variation, common translations, and the uncontrolled dilation
boundary term do not recover this derivative from the stated measurements.
