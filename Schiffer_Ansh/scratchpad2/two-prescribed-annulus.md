# One pair of sound-soft walls for two incident fields

The question concerns **one fixed pair of obstacles**, compared at the same
frequency for each of two distinct prescribed plane waves. Choosing a new
pair after changing the incidence would give a different result. Scale to
\(k=1\) in the plane.

Here is a constructive local result and a limitation of the construction.

* Every sufficiently small perturbation of the isolated double Dirichlet
  eigenvalue used in the simplest one-wave example is excluded for two
  directions, even for opposite directions and even with arbitrary common
  auxiliary components outside the shell.
* There are two strictly nested, strictly convex, analytic curves, each
  with no nonidentity Euclidean symmetry, enclosing a common Dirichlet
  eigenspace of real dimension **four**. For any preassigned sufficiently
  large disk there are two regular Helmholtz inputs on that disk, as close
  as desired to two specified circular harmonics, with outgoing corrections
  such that both total fields vanish on both curves. Their four real and
  imaginary parts are independent there in the shell.
* Near the circular example that starts this construction, once the first
  regular input is fixed, **at most one** nearby pair of walls can support
  four independent real parts of the two complex fields (counting real and
  imaginary parts). The second input must then belong to a complex space of
  dimension at most four. The precise neighborhood for this last claim
  includes a bound on the first outgoing correction on an interior circle,
  as in the one-wave construction.

The two inputs in the positive result are chosen together with the walls.
Producing these inputs from two actual plane waves and one common array of
auxiliary obstacles is a separate requirement.

## 1. Why even antipodal directions require four real modes

Suppose that the obstacles differ by filling the annulus between the two
curves. In the smaller obstacle's connected exterior let \(U_j=P_j+W_j\)
be the two total fields, \(P_j=\exp(i d_j\cdot x)\), \(W_j\) outgoing.
Equal far fields for each comparison imply zero trace of both fields on
the outer curve by Rellich uniqueness. The traces on the inner curve
vanish by the boundary condition.

Any real linear dependence has the form
\(\Re(c_1U_1+c_2U_2)=0\) on the shell, hence everywhere in the connected
exterior. Decay of the scattered terms forces \(\Re(c_1P_1+c_2P_2)=0\)
identically by averaging its squared modulus on expanding balls. For
nonopposite distinct directions all four exponentials are different.
For opposite directions the incident sum is purely imaginary, and the
scattered sum is then purely imaginary and outgoing, hence also incoming
and therefore zero. The incident sum itself must vanish on the obstacle
boundary. A nonzero such sum has zero set a union of parallel lines,
which cannot contain a closed regular Jordan curve. Thus in every case
\(c_1=c_2=0\).

Consequently the shell must have multiplicity at least four at 1. This
is the two-direction instance of the project's
[real rank argument](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/finite-list-for-prescribed-columns.md).
The multiplicity bound persists as an exclusion in a whole neighborhood
of any shell whose spectral cluster at 1 has rank at most three, by
continuity of Dirichlet eigenvalues under small \(C^1\) diffeomorphisms.
For example the small-core one-wave shell with outer radius tending to
\(j_{1,1}\) has only two levels near 1. Its levels converge to those of
the disk, by extension by zero for one inequality and a logarithmic cutoff
at the origin in the disk min-max spaces for the other.

**Outcome.** Ordinary perturbations of this one-wave example cannot give
two-wave ambiguity. The next experiment changes the shell spectrum first.

## 2. A transverse crossing of two nonradial double eigenvalues

On \(a<r<b\) write \(\lambda_{m,q}\) for the \(q\)-th Dirichlet level
of angular order \(m\ge0\). Multiplication of its radial part by
\(\sqrt r\) gives the one-dimensional operator
\[
 -\partial_r^2+(m^2-1/4)/r^2 .
\]
Set \(n=20\). For \(a\ge10\) choose \(b=b(a)\) so
\(\lambda_{1,2}=1\), equivalently the second subsequent zero of the
order-one solution vanishing at \(a\). Zeros are simple. For \(L_0=b-a\),
the interval min-max bounds give
\[
 2\pi\le L_0\le 2\pi(1-3/(4a^2))^{-1/2}<7 .
\]
At \(a=10\), \(b<17\), so \(\lambda_{n,1}\ge n^2/b^2>1\).
As \(a\to\infty\), \(L_0\to 2\pi\) and \(\lambda_{n,1}\to 1/4\).
Choose a crossing where \(\lambda_{n,1}=1\). Only these two angular
orders occur there. Indeed the first and second levels increase strictly
with angular order, and
\(\lambda_{0,3}\ge (3\pi/7)^2-1/400>1\).

For a real radial mode \(R_m\) vanishing at both endpoints, the slope
of the curve of constant eigenvalue in the \((a,b)\) plane is
\[
 s_m=\frac{aR_m'(a)^2}{bR_m'(b)^2}
     =\frac ba\,\frac{|H_m(b)|^2}{|H_m(a)|^2},
 \qquad H_m=J_m+iY_m .
\]
The first equality follows by integration by parts after varying the
Dirichlet endpoints. For the second, a unit real combination of \(J_m,Y_m\)
has derivative of magnitude \(2/(\pi r|H_m(r)|)\) at a zero, by the
Wronskian. In particular \(s_n<s_1\). To recall the inequality, Nicholson's
integral expresses \(|H_m(r)|^2\) as
\[
 \frac8{\pi^2}\int_0^\infty K_0(2r\sinh t)\cosh(2mt)\,dt .
\]
The ratio of the kernels \(K_0\) at \(b,a\) strictly decreases in \(t\),
since \((xK'_0/K_0)'=x(1-K_1^2/K_0^2)<0\), and the ratio of the
hyperbolic cosines at orders \(n,1\) strictly increases. Their covariance
in the normalized order-one measure at \(a\) is strictly negative.
This gives the claimed inequality and proves transversality.

**Outcome.** The target multiplicity is attained without numerical root
assumptions. The circular shell itself only admits finitely many angular
orders and cannot carry a physical traveling plane in the exterior of an
isolated concentric disk.

## 3. Preserve the entire four-dimensional eigenspace while breaking symmetry

Use as real orthonormal basis the cosine and sine modes of orders \(1,n\),
with radial factors \(R_1,R_n\). Write \(q_j\) for the column of their
four radial derivatives at \(j=a,b\). The derivative of the symmetric
four by four matrix of the isolated spectral cluster in radial displacements
\(h_a,h_b\) is
\[
 \int_0^{2\pi}
 \big(a h_a q_a q_a^T-b h_b q_b q_b^T\big)\,d\theta .
\]
For justification, pull the Dirichlet and mass forms back to the reference
annulus, use a small resolvent contour to project the four base modes to
the cluster, and orthonormalize using the positive inverse square root of
the mass Gram matrix. These operations are real analytic in any finite
analytic family of diffeomorphisms. Differentiating the eigenfunction
matrix equation, testing against the base modes and integrating by parts
gives the displayed expression, since the Eulerian derivatives have
boundary values \(-h_j q_j\). Derivatives of the frame cancel at the
scalar matrix.

Here are ten independent controls. The two mean displacements prescribe
the two block traces because \(s_n\ne s_1\). On the outer wall, sine and
cosine in orders \(2,2n\) independently prescribe the traceless parts of
the two diagonal blocks. The four products of the order-one and order-\(n\)
sines and cosines span precisely the sine and cosine pairs in orders
\(n-1,n+1\), giving all four cross entries from that same wall. All
radial derivative factors are nonzero.

Use actual domains given by a finite Laurent map
\[
 F(z)=z\left(1+\sum_{l>0}(c_l z^l+c_{-l}z^{-l})\right)
\]
of a circular annulus with variable endpoint radii. The two radii give
the mean controls. At order \(l\) the positive Fourier coefficient of
the radial displacement at \(j\) is
\(j(c_l j^l+\overline{c_{-l}}j^{-l})/2\). These two complex rows at
\(a,b\) are independent. Thus every listed variation is available within
this family. The implicit function theorem corrects the ten controls to
make the matrix exactly \(I_4\).

For example, take one additional parameter with first displacement
\(\cos l\theta+\cos((l+1)\theta+\delta)\) on each circle, where
\(l>2n\), \(\delta/\pi\) irrational. The ten corrections have zero first
derivative in this parameter. Both walls remain analytic and strictly
convex. Each centroid has zero first variation, since the displacement
has no first Fourier coefficient. Thus the two consecutive coefficients
of the radial graph about its centroid remain nonzero, excluding any
rotation. A sequence of reflection axes as the parameter tends to zero
would have a limiting angle \(\alpha\) with
\(l\alpha,(l+1)\alpha+\delta\in\pi\mathbb Z\), impossible. Any isometry
of the filled wall fixes its centroid. This proves the symmetry claim.

**Outcome.** These are actual nonsymmetric fourfold resonances. Mere
multiplicity says nothing yet about how far the modes continue.

## 4. Exact regular inputs and outgoing corrections on a prescribed collar

Fix \(0<h<a<b<L\), with as much margin as needed. Shrink the deformation
so \(F\) is univalent on a fixed, larger closed annulus and its image
contains the closed annulus \(h/2\le |x|\le 2L\). This follows by
\(C^1\) convergence to the identity on a still larger annulus, using
local injectivity and compactness, then winding numbers.

In the conformal variable \(z=e^{s+i\theta}\) each pulled-back eigenmode
\(v\) solves
\[
 v_{ss}+v_{\theta\theta}+Vv=0,\qquad
 V=|z F'(z)|^2 .
\]
The Fourier support of \(V\) belongs to a fixed finite interval
\([-D,D]\) throughout the deformation. On the original log interval the
Fourier coefficients \(v_m\) have zero endpoint values and satisfy
\[
 \|v_m\|_\infty\le C m^{-2}
       \max_{|l-m|\le D}\|v_l\|_\infty \quad (m\ne0)
\]
by the positive Dirichlet Green kernel for \(-\partial_s^2+m^2\).
All coefficients are bounded uniformly by elliptic regularity. Iterating
the inequality on the supremum tail gives decay faster than every
exponential, uniformly in the small parameter. The equation gives the
same for second derivatives, hence also first derivatives.

For completeness, propagate from a fixed middle slice to either side for
a fixed time \(T\) covering the larger annulus. For the mode pair
\((v_m,v_m'/(1+|m|))\) the free propagator over distance \(t\) is bounded
by \(C_T e^{|m|t}\). At distance \(t\) use the sum norm with weights
\(\exp((T+1-t)|m|)\). Propagation from any earlier slice is bounded in
these norms, and the finite shifts from \(V\) cost at most
\(\exp((T+1)D)\) times a uniform constant. The iterated integral series
therefore converges by the factorial volume of the ordered simplices.
This extends the modes, with continuous dependence on the deformation,
to the required collar. In particular the extensions converge on compact
subcollars with their derivatives to the reference modes. This argument
uses the finite angular support of the **coefficient**, without requiring
finite angular support of the deformed eigenfunctions.

Apply Green representation with the outgoing fundamental solution on
two fixed physical circles at radii strictly below \(h\) and above \(L\).
The outer contribution is regular on \(\overline B_L\), the inner one
outgoing for \(r>h\). This gives \(u=p+w\) for every complex shell mode.
The decomposition is unique, since the difference of two decompositions
glues to an entire outgoing solution. Choose the complex combinations
corresponding at the base to \(R_m(r)e^{im\theta}\), \(m=1,n\), and
normalize \(R_m=\cos\gamma_m J_m+\sin\gamma_m Y_m\). The reference
regular inputs are \(e^{i\gamma_m}J_m(r)e^{im\theta}\), with corrections
\(-i\sin\gamma_m H_m(r)e^{im\theta}\). The actual two inputs approach
these on \(\overline B_L\), and both actual total fields vanish on the
same two walls.

**Outcome.** The continuation and splitting step works for any fixed
finite collar if the deformation is sufficiently small. It gives no
control at infinity on the regular inputs.

## 5. A local obstruction to independent prescription of the second input

Use the analytic neighborhoods of the one-wave moving-wall lemma in
[the planar construction](https://github.com/jma02/schiffers-problem/blob/e24dac2bc77ce711866ba834196bbd9a941d4d8b/counterexample/one_wave_construction.tex), with the extension to nonconsecutive zeros in [Section 2 of the finite observation argument](two-prescribed-finite-receivers.md). In particular choose
\(L>\max(a^2,b^2)/h\) with a strict margin. The first regular field is
close in the supremum norm on \(\overline B_L\), and the outgoing
correction is close in the sum norm of its Fourier coefficients on \(r=h\).
The curves are close radial graphs. Put \(\gamma=\gamma_1\) and let
\(c\) denote the coefficient of \(H_1 e^{i\theta}\) in this correction.
Retain the scalar \(g=\Im(e^{i\gamma}c)\) as a free parameter.

For fixed first input and \(g\), the local one-wave lemma gives unique
nearby correction and walls. Here are the details of why its normalization
and uniqueness apply. Divide the first total field by \(z\), and solve
the equation for its real part to eliminate the graphs. At the reference
the radial derivatives \(R_1'(j)/j\) are nonzero. Any nearby physical
solution has these graphs, and its imaginary residual vanishes on each
graph, hence identically in the corresponding Laurent annulus by the
identity theorem. It therefore satisfies the projected equations used in
that lemma. All nonconstant derivative blocks are unchanged, since
\(\Im(R_1/r)=0\) identically. The constant equation has derivative
\((Y_1(a)\Re\dot c+J_1(a)\Im\dot c)/a\), nonzero on the kernel of
\(\dot g\), because \((Y_1(a),J_1(a))\) is a nonzero multiple of
\((\cos\gamma,-\sin\gamma)\). This proves the same implicit uniqueness
and analytic dependence even when \(\cos\gamma=0\).

Keep the first input at its base value for the moment. Varying the
radial phase to \(\eta\) and multiplying the total field by
\(e^{i(\gamma-\eta)}\) leaves the input fixed. The resulting outgoing
coefficient is \(c=-i e^{i(\gamma-\eta)}\sin\eta\), so \(dg/d\eta=-1\)
at the base. The two walls stay circular on this solution branch. Their
inner radius has nonzero derivative by the Wronskian, and their slope is
\(s_1\).

Now form the four-dimensional cluster matrix for these walls, in the
frame of Section 3, and use the diagonal entry for the order-\(n\)
cosine minus 1 as a scalar equation. Its derivative in \(g\) is nonzero
at the base, since \(s_1\ne s_n\) and the derivative in the outer radius
of the order-\(n\) eigenvalue is strictly negative. Thus for every fixed
nearby first input there is at most one nearby \(g\) for which the entire
cluster can equal 1. Four independent real quadratures require precisely
this. The walls are then fixed. The possible second inputs are contained
in a complex space of dimension at most four, by projecting the subspace
of decomposable complex shell eigenfunctions to their unique regular
parts. For the exact reference first input the walls must be the two
original circles, and the only orders available are \(\pm1,\pm n\).

**Outcome.** No open product of independently perturbed local inputs can
be handled by this fourfold construction. A successful array would have
to match the second input inside the finite-dimensional space determined
by the first, in addition to preserving the full cluster. The argument
does not preclude a specially tuned common array, or address pairs far
from this crossing.
