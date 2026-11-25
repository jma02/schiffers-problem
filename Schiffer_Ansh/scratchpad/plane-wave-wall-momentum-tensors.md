# Two measured momentum moments for both wall types and planar Neumann shape injectivity

Use \(U=e^{ikd\cdot x}+w\), \(w=r^{-(n-1)/2}e^{ikr}F(\theta)+O(r^{-(n+1)/2})\), the normal \(\nu\) pointing out of the solid, unnormalized spherical area, and \({\rm sym}(A)=(A+A^t)/2\). Initially the wall is smooth, with the \(C^2\) qualification for the principal planar conclusion below. All results use one fixed \(k,d\).

## Experiment 1. A common Green calculation, with signs

Let \(X=a+Bx\), \(B^t=-B,\ Bd=0\), and \(\ell=a\cdot d\). Then \(W_X=(X\cdot\nabla-ik\ell)U\) is outgoing and solves Helmholtz. Writing \(\xi=X\cdot\nu\), its far field is

\[
 G_X=(B\theta)\cdot\nabla_\theta F+ik\,a\cdot(\theta-d)F,\qquad G_X(d)=0.
\]

The outward Hermitian Green flux \((2ik)^{-1}\int(\bar U\partial_\nu W_X-W_X\partial_\nu\bar U)\) equals \(\int G_X\bar F\). The incident cross term vanishes because it is a constant multiple of \(G_X(d)\) by the plane-wave Green representation. An outgoing field alone obeys \(\int\Im(\bar W_X\partial_\nu W_X)=k\int |G_X|^2\).

On a soft wall put \(q=\partial_\nu U,\ J_S=\Im(\bar q\nabla_\Gamma q)\). Then \(W_X=\xi q\), and

\[
 \partial_\nu W_X=X_\top\cdot\nabla_\Gamma q-\xi\,{\rm div}_\Gamma\nu\,q-ik\ell q .
\]

The differentiated \(B\nu\) term has zero normal component. On a hard wall put \(f=U|_\Gamma\). Differentiating the zero normal derivative tangentially and using the boundary Laplacian gives

\[
 W_X=X_\top\cdot\nabla_\Gamma f-ik\ell f,\qquad
 \partial_\nu W_X=-{\rm div}_\Gamma(\xi\nabla_\Gamma f)-k^2\xi f .
\]

Indeed \(\nabla_\Gamma\xi=S X_\top-B\nu\) with \(S=\nabla_\Gamma\nu\); this accounts for differentiation of the Killing field as well as the surface curvature. Set \(p_S=|q|^2\) on a soft wall, \(p_H=k^2|f|^2-|\nabla_\Gamma f|^2\) on a hard wall. In either case \(\int\xi p=2k\Im\int\bar F G_X\), by the linear Green flux and integration by parts on the hard wall.

For pure translations define the real tangential vector on a hard wall by

\[
 (J_H)_j=k^2\Im(\bar f\,\nabla_j f)
            -\Im\sum_i\overline{\nabla_i f}\,(\nabla_\Gamma^2 f)_{ji}
\]

in any orthonormal tangent frame. In the hard quadratic Green identity integrate the conormal formula against \(\bar W_X\). The term from the covariant derivative of \(a_\top\) is real, because the shape operator is real symmetric. The remaining terms give \(\int(a\cdot\nu)\,a\cdot J_H-k(a\cdot d)\int(a\cdot\nu)p_H\). The soft formula gives the same expression using \(J_S,p_S\). Consequently, for either homogeneous wall,

\[
 \int_\Gamma \nu p=2k^2\int_{\mathbb S^{n-1}}(\theta-d)|F|^2,\qquad
 T={\rm sym}\int_\Gamma\nu\otimes J
 =k^3\int_{\mathbb S^{n-1}}(\theta\theta^t-dd^t)|F|^2 .
\]

One must retain the conjugated Hessian term with the displayed minus sign on the hard wall. The trace of \(T\) vanishes. Its quadratic form is strictly positive on \(d^\perp\) and strictly negative on \(d\), hence its inertia is exactly \((n-1,1,0)\). \(F\) is analytic and nonzero for either nonempty bounded obstacle, by uniqueness and the incident plane's impossibility at its support points (or its everywhere nonzero soft trace).

## Experiment 2. Full normal derivative on a planar Neumann wall

Suppose a real \(C^1\) normal velocity \(h\) has zero full far-field first variation. Rellich and the Neumann shape derivative imply the real-linear intrinsic equation

\[
 {\rm div}_\Gamma(h\nabla_\Gamma f)+k^2 h f=0 .
\]

In arclength \(s\) on any planar boundary component this is \((hf')'+k^2hf=0\). Multiplying by \(\bar f\) and taking the imaginary part makes \(h j\) constant, \(j=\Im(\bar f f')\). If the component has an open arc with \(h\ne0\) and the constant were zero, the trace \(f\) would have constant phase on a smaller nonempty arc where it is nonzero. The orthogonal real phase would have both zero Dirichlet and Neumann traces, contradicting unique continuation to its true traveling incident phase. The possibility \(f\equiv0\) on an open arc is likewise excluded. Thus on each active component \(j\) and \(h\) are nowhere zero and have fixed signs. In particular \(h=c/j\).

Multiplying the same differential equation by \(\bar f'\) and taking its imaginary part gives \(h j_H=0\), where \(J_H=j_H\tau\) and

\[
 j_H=k^2\Im(\bar f f')-\Im(\bar f'f'').
\]

If the component is active, \(j_H=0\) everywhere on it. The converse also holds whenever the derived velocity \(1/j\) has the required smoothness: its equation has zero imaginary pairings with both \(\bar f,\bar f'\), and \(f,f'\) are independent over the reals because \(j\ne0\).

Therefore the full shape derivative is injective at **every connected one-wall planar hard obstacle**, for every one traveling plane wave. If a velocity is active on all components then \(T=0\), contradicting its measured strict inertia. For \(N\) components the real dimension of the kernel is at most \(N-1\), since the boundary equations separate and each active circle contributes only a multiple of \(1/j\). More explicitly, among smooth components at least one cannot satisfy the two scalar conditions \(j\ne0\) everywhere, \(j_H=0\) identically, since otherwise a velocity active on all would exist. At \(C^2\) regularity, if the kernel projected nontrivially on every component its separated representatives could also be summed to make an everywhere-active one. Every kernel velocity is zero on any component whose area it preserves, because on an active component \(h\) has one strict sign. The entire area-preserving normal subspace is thus injective when each individual area is fixed. The dilation \(h=(x-c)\cdot\nu\) about any center is visible with any finite number of components, since its integral on each component is twice its positive area.

The one-component and everywhere-active contradictions also apply to \(C^2\) walls without assuming arbitrary second tangential derivatives of Neumann Cauchy data are continuous. The shape equation is valid weakly; \(f\) is \(C^1\) and \(h j\) is constant distributionally. Once an active \(h\) is everywhere nonzero, \((hf')'=-k^2hf\) makes \(f\) intrinsically \(C^2\) on that component. If all walls are active, the integrated hard conormal formula for \(\partial_eU\) then has its ordinary continuous terms on the whole boundary. It holds weakly already by differentiating the Neumann condition under translation, or by integration by parts. No unverified pointwise third derivative of the physical wall is required.

In fact every global affine velocity \(h=(v+Ax)\cdot\nu\) is detected unless its normal speed vanishes identically. Its integral on each component is \({\rm tr}(A)\) times that component's area. A nonzero trace makes every component active; zero trace makes every component area-preserving. These are precisely the two preceding cases. Consequently the affine orbit of every planar hard template, including multiple components, has an immersive one-column observation map modulo its geometric stabilizers.

## Experiment 3. Higher-dimensional kernel constraints

Put \(J_f=\Im(\bar f\nabla_\Gamma f)\), and \(C_{ij}=\Im(\overline{\nabla_i f}\nabla_j f)\), a real skew tensor. A normal velocity invisible at a Neumann wall satisfies

\[
 {\rm div}_\Gamma(hJ_f)=0,\qquad
 \nabla^i(h C_{ij})=-h(J_H)_j .
\]

The first identity is the imaginary part of the shape equation tested against \(\bar f\); the second follows by the product rule using its conjugate and Hessian symmetry. Dimension one has \(C=0\). On a connected real-analytic wall in every dimension, if the differential of \(f:\Gamma\to\mathbb C\) has real rank at most one on any relatively open patch, then \(C=0\) everywhere by analyticity. Nonzero \(h\) would force \(J_H=0\) on an open set and hence everywhere, contradicting the measured tensor. This proves full normal derivative injectivity for any one-wall analytic hard obstacle with that rank property. It includes axial illumination of a body of revolution.

There is a topological necessary condition without analytic geometry. For each connected component of the open set \(\{h\ne0,f\ne0\}\), the phase \(f/|f|\) has a loop of nonzero winding. Otherwise lift its phase to a real angle \(\alpha\) on that component. Test the first divergence equation there by the bounded \(\arctan\alpha\), cutting off near \(|h|<2\epsilon\) and \(|f|<2\epsilon\). The errors tend to zero: at the \(h\) cutoff the flux contains \(h\), and at the \(f\) cutoff \(J_f=O(|f|\,|\nabla f|)\). The derivatives of the cutoffs cost \(O(1/\epsilon)\) only on the shrinking strips \(\epsilon<|h|,|f|<2\epsilon\), respectively. The main term has the sign of \(h\) and forces \(\nabla\alpha=0\) by Fatou. Neumann Cauchy uniqueness again forbids a constant phase on even an open subset. Thus if the nonzero-trace region of each whole component has a global phase lift, the full normal derivative is injective. This includes nowhere-zero traces on simply connected walls.

For smooth bodies of revolution about the incident axis in \(n\ge3\), a boundary component meeting that axis needs no real analyticity hypothesis. Along its meridional profile \(s\) with radius \(r(s)\), \(f=f(s)\) by symmetry. In polar-orbit direction \(\eta\), the first divergence equation reads

\[
 \partial_s\big(r(s)^{n-2}h(s,\eta)\Im(\bar f(s)f'(s))\big)=0 .
\]

The orbit collapses at an endpoint on the axis, forcing this conserved quantity to be zero for every \(\eta\). A nonzero \(h\) on an open set would give constant trace phase on an open arc of the profile and hence an open wall patch. Thus each such component is inactive, for arbitrary velocities. This also proves full injectivity for arrays of rotationally invariant components all meeting the incident axis; a toroidal component does not supply the collapsing endpoint.

## Experiment 4. Local and quantitative information from the soft tensor

On every nonempty open soft wall patch \(J_S\) is nonzero at some point. Otherwise, where \(q\ne0\), the conormal phase is constant and the orthogonal physical quadrature has zero Cauchy data; \(q\) cannot be identically zero on a patch either. For the eigenvector \(e\) of the unique negative eigenvalue, \(|(e\cdot\nu)(e\cdot J_S)|\le |J_S|/2\) pointwise by tangency. Equality in the resulting \(L^1\) bound would force \(|e\cdot\nu|=1/\sqrt2\) on the dense open set where \(J_S\ne0\), conflicting with a support point with \(\nu=\pm e\). Thus

\[
 \int_\Gamma |J_S|>2|\lambda_{\min}(T)|.
\]

For fixed \(e\) with \(e^tTe\ne0\), the sign population where \((e\cdot\nu)(e\cdot J_S)\) has the sign of \(e^tTe\) carries at least \(2|e^tTe|\) of \(|J_S|\)-mass. A known sup bound on \(|J_S|\) turns this into a positive area bound. If the candidate wall satisfies \((x-c)\cdot\nu\ge s>0\), a measured enclosing sphere gives a uniform \(L^2\) bound on \(q\). In fact the dilation flux \(\Phi_R(c)\) computed on that sphere satisfies \(\int_\Gamma (x-c)\cdot\nu\,|q|^2=\Phi_R(c)-2k^2\int_{B_R\setminus K}|U|^2\). Hence \(\int|q|^2\le\Phi_R(c)/s\). Cauchy–Schwarz gives

\[
 \int_{\{q\ne0\}} |q|^2|\nabla_\Gamma\arg q|^2
   >4s\,|\lambda_{\min}(T)|^2/\Phi_R(c).
\]

On any connected real analytic soft wall the orthogonal complement of the span of \(J_S\) on an arbitrary open patch has dimension at most one, and meets \(d^\perp\) only at zero. Indeed each annihilation relation extends to the whole wall, making that linear space totally isotropic for the Lorentz-signature form \(T\); \(T\) is strictly positive on \(d^\perp\).

For a rotation about \(c\) with \(Bd=0\), put \(X=B(x-c)\). The soft quadratic identity gives \(\int_\Gamma(X\cdot\nu)(X\cdot J_S)=k\int |G_X|^2\), since \(\ell=0\). On a connected analytic wall, zero of this product on any relatively open patch propagates to the entire wall. The far field is then invariant under the corresponding rotation group, with the translation phase for \(c\) included. The rigid orbit of every admissible soft rival lies in the same finite exact fiber, forcing each such rival to have that geometric rotational symmetry. In particular a soft patch with \(X\cdot\nu\) nonzero cannot have \(X\cdot J_S\) identically zero if the connected analytic candidate lacks this symmetry. On multiple components the other flux contributions must also be accounted for.

**What worked.** The intrinsic hard current gives the same nonzero measured tensor as its soft counterpart. On a planar component a kernel velocity would annihilate that hard current and have one strict sign, forcing injectivity when all components are active. A phase-lift criterion and a rank-one boundary trace extend full injectivity to all-dimensional classes.

**What failed.** Tensor inertia alone does not give the sign of the scalar tangential phase current at every point; it controls weighted sign populations. With several hard boundary components the tensor can be carried by the inactive components, and the argument leaves open whether an isolated active component can occur in an actual configuration.
