# What must a false boundary look like without rotational symmetry?

**Result.** In \(N=2,3\), for either boundary condition, one plane wave
distinguishes any two candidates whose \(C^2\) boundaries have **no
relatively open real-analytic patch**. This is stronger as a hypothesis
than merely not being globally analytic; a surface with a single rough
spot need not qualify. Both candidates must be in the class. There is no
size or symmetry condition.

More precisely, for two distinct candidates with identical data, at least
one boundary has an exposed patch inside the other's exterior, and **each
such patch contains an analytic subpatch**. For Dirichlet the latter
conclusion works in all dimensions. For Neumann in \(N\ge3\) the argument
below uses \(N-2\) linearly independent measured directions.

This is an application of the analytic-extension approach of Honda, Nakamura
and Sini, [Math. Ann. 355 (2013), 401-427](https://doi.org/10.1007/s00208-012-0786-0).
Their Helmholtz Neumann result uses \(N-1\) independent inputs. Here the
extra real tangent direction comes from interference with the outgoing
wave; it is important to verify that rank, not just count real parts.
No claim about priority is needed for the argument.

## Two local facts

1. If a nonidentically zero real-analytic scalar \(f\) on a connected open
   set vanishes on a \(C^1\) hypersurface patch \(S\) inside it, then \(S\)
   contains an analytic subpatch. Pick a point of *minimum* vanishing order
   \(h\) among points of \(S\). The order is finite by analyticity.
   Some derivative of order \(h-1\) has nonzero gradient there and vanishes
   on all of \(S\). Its regular zero set is analytic and locally coincides
   with \(S\) by the implicit function theorem and equality of dimensions.
2. Suppose finitely many analytic real vector fields tangent to \(S\) have
   rank at least \(N-1\) *somewhere in the connected ambient domain*.
   If the rank is \(N-1\) at some point of \(S\), take \(N-1\) independent
   ones there. Their successive local flows starting at that point stay in
   \(S\). Varying the flow times gives an analytic parametrization of a
   subpatch, by the rank theorem. If the rank is smaller everywhere on \(S\),
   take an \((N-1)\)-rowed minor of the fields which is nonzero somewhere
   in the ambient domain. This analytic scalar vanishes on \(S\); apply
   fact 1. No integrability of the fields *off* the patch is assumed.

## Applying the facts to a single measurement

Use the notation of `angular-obstruction.md`. After relabelling, \(G\) is
a proper nonempty open subset of the connected \(E_2\); hence its boundary
relative to \(E_2\) is nonempty. Near such a point there is a \(C^2\) patch
\(S\) of \(\partial D_1\) in \(E_2\), with \(G\) on the exterior side.
The field \(u_2\) is analytic across \(S\) and satisfies \(Bu_2=0\) there.
For Dirichlet, apply fact 1 to \(\Re u_2\), which cannot be identically
zero since it is a cosine plus a decaying scattered field.

For Neumann, the real and imaginary gradients are both tangent on \(S\).
One real gradient nonzero somewhere suffices in 2D. In 3D we need rank
two somewhere. It would be wrong to infer this just from independence of
the functions: the gradients of \(\cos(kx\cdot d)\) and \(\sin(kx\cdot d)\)
are everywhere parallel.

Write \(p=(N-1)/2\) and \(A(\omega)=u_\infty(\omega,d)\) for \(D_2\).
If \(D_2\) is nonempty, \(A\not\equiv0\): otherwise Rellich would give zero
scattering, and the plane wave alone cannot satisfy Neumann on the entire
boundary. At a maximizer of \(x\cdot d\) on \(\overline{D_2}\), the
normal is parallel to \(d\). This also deals with comparisons to an empty
obstacle (Dirichlet is immediate).

Normalise the complex gradient by a nonzero scalar, which does not change
the pointwise real span of its real and imaginary parts:
\[
 Z(r\omega)=\frac{\nabla u_2(r\omega,d)}{ik\,e^{ikr\omega\cdot d}}
  = d+r^{-p}\omega A(\omega)e^{ikr(1-\omega\cdot d)}+O(r^{-p-1}).
\]
Here the differentiated far-field asymptotic follows, for example, by
differentiating the outgoing Green representation over a fixed enclosing
sphere: the leading derivative multiplies the far field by \(ik\omega\);
derivatives of the amplitude are one order smaller. This does not require
differentiating an unspecified big-O estimate.

Choose \(\omega\) not parallel to \(d\) with \(A(\omega)\ne0\). Take a
sequence \(r\to\infty\) such that
\(A(\omega)e^{ikr(1-\omega\cdot d)}=i|A(\omega)|\). Along it,
\[
     \Re Z\longrightarrow d,\qquad
     r^p\Im Z\longrightarrow |A(\omega)|\omega .
\]
These limits are independent, so the two real gradients have rank two at
some finite exterior point. Fact 2 now forces an analytic subpatch of any
exposed Neumann boundary in 3D. Experiment 3 checks the interference term,
including its phase, against the full partial-wave gradients on a hard sphere.

In \(N>3\), take \(N-2\) independent incident directions, choose \(\omega\)
outside their span with \(A_1(\omega)\ne0\), and use the same sequence for
the first wave. The \(N-2\) real parts of the normalised gradients tend to
the \(N-2\) directions; the scaled imaginary part for the first wave tends
to a nonzero multiple of \(\omega\). This supplies rank \(N-1\).

**What this does not exclude:** an analytic false boundary. For Neumann
in 3D, where the two gradients span the tangent plane, a further necessary
condition is that their Lie bracket be tangent too. Testing for an entire
closed surface satisfying this condition (not just a point of vanishing
determinant) is a possible next experiment, not a uniqueness proof.
