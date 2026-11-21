# What fixed-frequency operator identities cannot prove on their own

Does unitarity plus reciprocity force a collision on prescribed
plane-wave columns to be trivial? Here is an exact **abstract operator
counterexample to that inference, not an acoustic obstacle pair**. It
also has infinite rank, a finite-dimensional relative nullspace on
square-integrable incident densities, and the simple radial crossing
found in [the frequency test](frequency-crossing.md).

Work on a circle with normalized measure. Let \(d_1,\ldots,d_m\) be
**any** prescribed directions. Pick a real degree-one odd harmonic \(h\)
of unit norm with \(h(d_j)\ne0\) for all \(j\). For any positive integer
\(L\), put
\[
 g_t(\omega)=t+\prod_{j=1}^m (1-(\omega\cdot d_j)^2)^L .
\]
The real parameter \(t\) plays the role of \(k-k_0\) near zero. Take the
positive injective Poisson convolution \(H\) with Fourier multipliers
\(r^{|n|},\ 0<r<1\). Let \(M_g\) denote multiplication, \(P_h\) the
orthogonal projector onto \(h\), and
\[
 Q_t=I-P_{g_t h},\qquad
 B_t=\epsilon M_{g_t} Q_t H Q_t M_{g_t},\qquad
 S_\ell(t)=e^{i\phi P_h}e^{i\ell B_t},\quad \ell=1,2.
\]
Here \(0<\phi<\pi\); choose \(\epsilon>0\) so \(2\|B_t\|<\pi\) locally.

- \(B_t\) is positive, symmetric, compact and annihilates \(h\).
  Since \(H\) is positive injective and \(g_t\ne0\) almost everywhere,
  its \(L^2\) nullspace is **exactly** \(\operatorname{span}h\).
  Thus \(B_t\) is infinite rank. The two factors in \(S_\ell\) commute.
- \(S_\ell\) is unitary. It is symmetric under transposition (not
  Hermitian) and commutes with simultaneous antipodal reflection: \(g_t\)
  is even, \(h\) is odd and the Poisson kernel is even in angular
  difference. Hence \(S_\ell-I\) satisfies the usual reciprocity
  \(A(\hat x,d)=A(-d,-\hat x)\). Its kernel is jointly real analytic
  in the angles and in \(t\). For example \(B_t\) has kernel analytic
  on a fixed small complex angular strip in both arguments, and
  \(e^{i\ell B_t}-I=i\ell B_t+B_t C_\ell(B_t)B_t\) for an entire
  function \(C_\ell\); the outer kernels supply that strip to the
  second term. These are the normalized scattering operators, with
  irrelevant far-field scalar conventions suppressed.
- At \(t=0,\ B_0\delta_{d_j}=0\). The two operators have *equal nonzero*
  scattered columns there, proportional to \(h(\hat x)h(d_j)\).
  Their difference has infinite rank and nullspace of dimension one
  on \(L^2\): it is \(e^{i\phi P_h} b(B_0)B_0\) where
  \(b(s)=(e^{2is}-e^{is})/s,\ b(0)=i\) is nonvanishing on the
  spectrum. The measured Dirac masses are not \(L^2\) vectors.
- All angular derivatives of their column difference of order less
  than \(2L\) vanish at each specified direction: the rightmost \(M_{g_0}\)
  supplies that zero. Nonetheless the **radial derivative** does not
  vanish on any of the matching columns. At \(t=0\),
  \(B'_0\delta_{d_j}=\epsilon M_{g_0}Q_0 H\delta_{d_j}\ne0\).
  Indeed \(g_0h\) vanishes at \(d_j\), whereas the translated Poisson
  kernel is strictly positive there. Derivatives of the other factors
  vanish against \(B_0\delta_{d_j}=0\) in the product above.

`operator_control.py` compares the kernels on two quadrature grids,
checks both on-shell identities, and differentiates in \(t\) without
using the derivative formula. The continuum rank/nullspace statement
is analytic; counting tiny singular values of a discretized compact
operator would not certify it.

**Worked:** for any prescribed finite list, nonzero common columns can
coexist with the exact energy/reciprocity identities, finite-dimensional
relative \(L^2\) nullspace and first-order radial separation. **What
failed:** this construction has no impenetrable boundary satisfying the
local homogeneous boundary condition. It rules out an operator-only
proof using the properties checked here, not uniqueness for obstacles.
