# One prescribed soft plane wave identifies a residual set against every rival

Fix **one** \(k>0\) and **one** incident direction \(d\), in any \(N\ge2\).
In each admissible \(C^2\) boundary embedding chart there is a residual
set of sound-soft references \(D\) such that
\[
  A_{D'}(\cdot,d)=A_D(\cdot,d) \quad\Longrightarrow\quad D'=D
  \qquad\text{for every admissible sound-soft }D'.
\]
Only the reference is generic; there is no restriction on the rival's
size, topology or regularity beyond the PDF. Residual means a set
containing an intersection of countably many open dense sets. The same
statement holds in the \(C^\infty\) embedding topology, still against
arbitrary admissible \(C^2\) rivals. It is not a probability statement
or a conclusion about every reference.

The new step is that, generically, the *physical exterior* total field
has **no \(C^1\) hypersurface patch of complex zeros**. Such a patch
would be needed by any rival protruding beyond the reference. The
opposite containment follows from [the rough-boundary argument](prescribed-generic.md).
The proof varies hypothetical references to establish genericity, not
the measurement. It uses no measured shape derivative, second wave,
frequency derivative or prior bound on the number of alternatives.

## 1. Reduce a possible wall to a simple real zero on a fixed line

Let \(u=u_D\) be the total field and \(E_D=\mathbb R^N\setminus\bar D\).
Use the countable family of closed coordinate line segments whose fixed
coordinates and endpoint coordinates are rational. For each such segment
\(L\), consider the following open set of embeddings: \(L\subset E_D\),
\(\Re u\) has strictly opposite signs at its endpoints, and its derivative
along the segment has a strict constant sign on the closed segment.
There is a unique real-part zero \(p_D\) on \(L\); call the condition
\(\Im u_D(p_D)=0\) bad in this open set. It is relatively closed.
Indeed the field is continuous in the shape with values in \(C^1(L)\):
pull the truncated exterior problem back by a diffeomorphism fixed near
\(L\) and near the outer sphere; use continuity of its variational
inverse followed by interior regularity on \(L\). The simple crossing
then moves continuously.

If the complex field vanishes on an exterior \(C^1\) hypersurface patch,
\(\nabla\Re u\) is nonzero somewhere on it. Otherwise \(\Re u\) has
zero Cauchy data on the patch, hence vanishes in the connected exterior
(extend by zero from one side locally and use unique continuation).
This contradicts the cosine incident part at infinity. Near a regular
point the patch is open in the regular zero graph of \(\Re u\).
A rational coordinate segment crosses this smaller graph monotonically
and satisfies the bad condition. It is enough, therefore, to prove
that none of the relatively closed bad sets has interior.

## 2. Two independent boundary displacements at a persistent crossing

Suppose a bad set contains an open set of shapes. Pick a smooth
reference in it (smooth embeddings are \(C^2\)-dense). Write
\(p=p_D\), let \(e\) be the segment direction, and put
\[
 a=\partial_e u(p),\qquad b(y)=\partial_\nu u(y),\qquad
 c(y)=\partial_{\nu_y}G_D(p,y)\quad(y\in\Gamma=\partial D).
\]
Here \(\Re a\ne0\), \(\nu\) points into the physical exterior, and the
outgoing Dirichlet Green function is normalized for \(-\Delta-k^2\).
For the outgoing Dirichlet solution operator \(P\) with boundary value
\(g\), Green's formula gives \(Pg(p)=\int_\Gamma c(y)g(y)\,dS_y\).
Write \(\Lambda g=\partial_\nu Pg\), with kernel \(T(x,y)\) relative
to \(dS_y\). Kernels involving \(p\) and the wall are smooth because
they are separated. No Green function of a rival is used.

Perturb the embedding by the **fixed base normal graph**
\(y\mapsto y+(s h(y)+t l(y))\nu(y)\) with real smooth \(h,l\).
The Eulerian derivative \(v_h\) at a fixed spatial point is outgoing
and has Dirichlet value \(-hb\), so \(v_h=-P(hb)\). For **disjointly
supported** \(h,l\), the mixed derivative \(v_{hl}\) has boundary value
\[
       -h\partial_\nu v_l-l\partial_\nu v_h
             =h\Lambda(lb)+l\Lambda(hb).                              \tag{1}
\]
These formulas follow by differentiating the zero total-field trace
on the moving graph. In general there is also
\(-hl\,\nu^{\mathsf T}\nabla^2u\,\nu\), which vanishes here. There is
no second displacement of the graph in these coordinates. To justify
the differentiations, smoothly extend the displacements to a collar,
fixing \(L\) and the enclosing sphere. The pulled-back elliptic forms
depend smoothly on the two parameters and the exterior operator with
exact radiation condition on the sphere is invertible. Differentiating
the inverse and using local smooth boundary regularity gives the
material derivatives and hence the displayed Eulerian trace identities.
In the fixed interior of the exterior, differentiation leaves the
Helmholtz equation homogeneous. See also [Potthast's first derivative](https://doi.org/10.1088/0266-5611/10/2/016)
and [higher-order shape Taylor calculus](https://arxiv.org/abs/2501.03719).

Write the moving real-part zero as \(p+z(s,t)e\), \(z(0,0)=0\).
By the real implicit function theorem \(z\) is real and twice
differentiable. Under the interior-of-bad-set hypothesis this is
also a **complex** zero for all small \(s,t\). First differentiation
gives \(v_h(p)+a z_h=0\), so for all real \(h\)
\[
                  c(y)b(y)/a\in\mathbb R \qquad(y\in\Gamma).           \tag{2}
\]
This is only a phase relation, not yet a contradiction. For the mixed
derivative, divide by \(a\) and take imaginary parts to eliminate the
unknown **real** \(z_{hl}\):
\[
  \Im\{[v_{hl}(p)+\partial_e v_h(p)z_l+
                 \partial_e v_l(p)z_h+\partial_e^2u(p)z_h z_l]/a\}=0 .
\]
All terms other than \(v_{hl}\) have smooth bilinear kernels on
\(\Gamma\times\Gamma\): each is a product of first-order integrals
with smooth kernels. By (1), by symmetry \(T(x,y)=T(y,x)\) (Green's
bilinear identity for two outgoing fields), and by testing with arbitrary
disjoint supports, the function
\[
    \Im\!\left[T(x,y)\frac{c(x)b(y)+c(y)b(x)}{a}\right],\quad x\ne y,  \tag{3}
\]
must therefore agree **off the diagonal with a single smooth kernel
across the diagonal**. Distributions supported on the diagonal are not
being sampled or declared smooth. The symmetric sum in (3), rather
than either of its summands separately, is essential.

## 3. The singularity forces a locally constant ratio

On a connected patch with \(b\ne0\), write \(b=|b|e^{i\theta}\)
locally and \(c/a=\rho\,\bar b\); \(\rho\) is smooth and real by (2).
Every nonempty physical wall patch has a subpatch with \(b\ne0\), by
boundary Cauchy uniqueness for \(u\). The imaginary part of \(T\)
has a smooth kernel: Green's flux identity expresses the anti-Hermitian
part of \(\Lambda\) as a dimensional constant times \(F^*F\), where
\(F\) sends Dirichlet boundary values to outgoing far fields. Its
kernel is smooth for a smooth wall (propagate first to a separated
enclosing sphere). By transpose symmetry this is exactly the imaginary
part of the kernel, up to a constant. It follows from (3) that
\[
   \Re T(x,y)\, Q(x,y),\qquad
   Q(x,y)=(\rho(x)-\rho(y))\,\Im(\bar b(x)b(y)),                       \tag{4}
\]
must agree off diagonal with a smooth function. In particular if
\(y=x+rv+O(r^2)\) in a wall chart, \(v\ne0\),
\[
        Q(x,y)=-r^2 |b(x)|^2\,d\rho_x(v)d\theta_x(v)+O(r^3).           \tag{5}
\]

For \(N\ge3\), \(\Re T(x,y)\) has nonzero leading order \(r^{-N}\)
along each such direction. Here is the precise local fact used. On
a smooth wall the Helmholtz Dirichlet-to-Neumann map is a classical
pseudodifferential operator with principal symbol \(-|\xi|_g\) for
this normal (see [the Helmholtz DtN survey](https://doi.org/10.4171/JST/399)).
The principal boundary calculation is local: in flattened coordinates
the decaying half-space Fourier mode is \(e^{-s|\xi|_g}\); the mass
term and the outgoing condition do not alter its first-order symbol.
Equivalently use a local elliptic collar parametrix; its difference
from the exterior solution operator is smoothing on a smaller patch.
The off-diagonal inverse Fourier kernel of \(|\xi|\) in \(N-1\)
variables is a nonzero multiple of \(|x-y|^{-N}\) (differentiate
the half-space Poisson kernel). In local orthonormal coordinates
the order-zero remainder is \(o(r^{-N})\); this follows, for example,
by a dyadic symbol decomposition and integration by parts away from
the diagonal. Smooth positive coordinate densities do not cancel the
leading coefficient. Thus boundedness of (4) forces
\[
                d\rho_x(v)d\theta_x(v)=0\quad\text{for all tangent }v. \tag{6}
\]
The planar replacement for this step is given below.

Two nonzero real linear forms cannot have pointwise-zero product on
an entire vector space. Thus \(d\rho=0\) wherever \(d\theta\ne0\).
The latter points are dense in any patch with \(b\ne0\): constant
phase on an open subpatch would give zero Dirichlet and normal data
there for \(\Im(e^{-i\beta}u)\) for some constant \(\beta\).
Continuation to infinity contradicts the nondecaying sine of the
incident wave. Hence \(d\rho=0\) throughout a connected smaller patch.
Now \(G_D(p,\cdot)-a\rho\,\bar u\) has *both* Dirichlet and Neumann
data zero there. It must vanish in \(E_D\setminus\{p\}\), which is
connected even in \(N=2\); no radiation requirement on \(\bar u\)
is used in this continuation. This contradicts the point-source
singularity of \(G_D\) at \(p\). This is where the geometric phase
relation would conflict with a physical solution.

## 4. In the plane the leading power cancels, but the logarithm does not

Here \(r^{2-N}=1\), so the leading-power argument would not give (6).
Use smooth conformal collar coordinates \(\Phi(s,t)\), exterior \(t>0\),
with metric \(\lambda(s,t)^2(ds^2+dt^2)\). Such coordinates are local:
a positive harmonic function with zero data on a smaller smooth wall
arc has nonzero inward derivative by Hopf's lemma; it and its local
harmonic conjugate give coordinates up to that arc. One can obtain the
positive function on a bounded smooth auxiliary subdomain with the same
arc and nonnegative nonzero data supported elsewhere. The transformed
equation is the flat Laplacian plus \(V=k^2\lambda^2>0\).

For the derivative \(\partial_t\) into this collar the local DtN symbol
in the \(s\) coordinate is
\[
                -|\xi|+\frac{V(s,0)}{2|\xi|}+O(|\xi|^{-2}).
\]
For detail, factor the local elliptic operator to all symbol orders,
using the decaying root for \(\partial_t=B(t)\). Its symbol \(b\)
satisfies \(b\# b+\partial_t b-\xi^2+V=0\), where \(\#\) is symbol
composition. The principal term is \(-|\xi|\) independent of \(s,t\),
the order-zero term is zero, and the equation at degree zero gives the
displayed term of degree \(-1\). This is the local boundary factorization
in [Lagace and St-Amant, section 2](https://arxiv.org/abs/2003.02143);
the opposite convention for the normal reverses the sign. A cutoff
Poisson parametrix for sources on a smaller arc has smooth residual
there, to all orders, by this factorization. Commutators with the
spatial cutoff act away from the source arc, where its kernel is
already smooth. The residual equation and the residual Dirichlet data
therefore have compactly supported smooth kernels, including after
differentiation in the boundary source variable. Solving for the
outgoing correction and using elliptic boundary regularity gives a
smooth kernel in both variables on the smaller arc. Thus no restriction
on the rest of the boundary or on interior eigenvalues is introduced.

At fixed \(x\), the kernel of the order \(-2\) remainder is bounded
(integrability in one frequency variable). Off diagonal, the first
term gives a nonzero multiple of \((s_x-s_y)^{-2}\) and the second gives
a nonzero multiple of \(V(s_x,0)\log|s_x-s_y|\). These Fourier kernel
statements follow by high-frequency cutoff and Abel regularization.
To recover the physical kernel relative to arclength, multiply by
\(1/[\lambda(s_x,0)\lambda(s_y,0)]\), for the normal and measure
respectively. This is smooth and strictly positive. Consequently
the leading term times \(Q\) extends smoothly, since \(Q\) is a smooth
multiple of \((s_x-s_y)^2\). The remaining term is
\(O(|s_x-s_y|^2|\log|s_x-s_y||)\); if smooth, it must have zero value
and first derivative and a bounded quotient by \((s_x-s_y)^2\).
The nonzero log coefficient and (5) contradict this if
\(d\rho_x(v)d\theta_x(v)\ne0\). The bounded remainder cannot cancel
the logarithm. This proves (6) on any smooth physical boundary arc.

There is an independent fixed-geometry check: for a disk of radius
\(R\), the Fourier multipliers are
\[
  \lambda_n=k\frac{H^{(1)\prime}_{|n|}(kR)}{H^{(1)}_{|n|}(kR)}
           =-\frac{|n|}{R}+\frac{k^2R}{2|n|}+O(|n|^{-2}).
\]
The recurrence \(H'_m=H_{m-1}-mH_m/(kR)\) at this argument and the
[fixed-argument large-order expansion](https://dlmf.nist.gov/10.19)
give the displayed remainder (in particular \(H_{m-1}/H_m=
kR/(2m)+O(m^{-2})\)). For angular difference \(s\ne0\), with kernel
relative to \(d\phi/(2\pi)\), the real part is therefore
\[
       \frac{1}{2R}\csc^2(s/2)-k^2R\log(2|\sin(s/2)|)+O(1).           \tag{7}
\]
Indeed Abel-sum the \(|n|\) term, sum the cosine series with coefficients
\(1/|n|\), and bound the absolutely summable remainder. Arclength
normalization just multiplies (7) by a nonzero constant. Both derivations
use the actual positive \(k\); replacing the kernel by its Laplace
leading part loses the argument.

**An individual smooth reference.** At *any* of its simple line crossings
that is a complex zero, the real scalar defect \(D\mapsto\Im u_D(p_D)\)
has a nonzero first or second variation. Otherwise its first derivatives
and all mixed second derivatives would vanish; since the real part at
the moving crossing is identically zero by definition, steps 2-4 go
through at that reference alone. Polarization gives a single real
displacement with nonzero quadratic variation if all first variations
vanish. This statement does not require the crossing to be part of a
wall. Nor does breaking one crossing exclude a different wall elsewhere.

## 5. Put the two containments together

We have ruled out an interior for each relatively closed bad set in its
open segment gate. Its closure in the whole chart remains nowhere dense
(the boundary of the gate has empty interior). Avoid all of these
countably many sets. The resulting reference has no exterior complex
nodal hypersurface patch. If \(D'\not\subset D\) matched the data, it
would supply just such an exposed patch in \(E_D\), by Rellich and the
[unbounded common exterior comparison](angular-obstruction.md).
So \(D'\subset D\). Independently avoid the meagre set of embeddings
having an open analytic boundary patch. If \(D\not\subset D'\), an
exposed reference patch in \(E_{D'}\) must contain an analytic subpatch
by [the analytic zero-set argument](exposed-patch.md), impossible.
Thus \(D\subset D'\) as well. Neither proof counts or compactifies
the possible \(D'\). Smooth base points in the perturbation argument
are used by density, not because the residual references must be smooth.

For the smooth-topology assertion, the same line conditions are open
and their closed bad sets have empty interior by the same variations at
a smooth reference. To obtain the reverse containment in this topology
one must still exclude analytic wall patches; it would be wrong to
exclude *smooth* patches. In each of the countably many graph charts
and smaller compact disks of [the category argument](prescribed-generic.md),
analyticity forces \(\sup|\partial^\alpha f|\le m^{|\alpha|+1}|\alpha|!\)
for all multiindices for some integer \(m\). Each such condition is
closed in \(C^\infty\) and has empty interior. A neighborhood controls
only finitely many derivative orders, say through \(j\); a smooth cutoff
times \(n^{-j-1}\cos(n y_1+\beta)\) inside the disk is small through
order \(j\) but violates the given bound at order \(j+2\) for large
\(n\) and a suitable phase. Thus an analytic patch is again meagre.

## Controls and limitations

`shape_wall_control.py` tests (1) at a disk using two disjoint angular
bumps. The mixed response at an exterior probe is predicted from the
undeformed disk's Dirichlet-to-Neumann multipliers. Separately four
outgoing multipole fits impose the boundary trace on the actual
deformed curves. At order 80 the centered mixed-difference errors
are \(2.75\cdot10^{-6},6.89\cdot10^{-7},1.73\cdot10^{-7}\) at steps
0.02, 0.01, 0.005. The derivative magnitude is about 0.0061; an initial
absolute size assumption of 0.03 was wrong. The control instead tests
step and angular-order convergence relative to the signal.

For the separate diagonal control use \(R=1,k=2.1\), \(\rho(\phi)=
\sin\phi,\ b(\phi)=e^{i\phi}\), at \(x=0\). These are test weights,
not inferred physical traces. Here \(Q=-\sin^2s\); the Laplace term
times \(Q\) is smooth. Subtract it analytically. The finite Fourier
residual after subtracting the known logarithmic series is bounded;
the logarithmic divided-difference slope tends to \(k^2R=4.41\)
(4.41003 at the smallest scale). This tests the cancellation separately
from (1), not the Baire conclusion by sampling obstacles.

**Worked:** one *unchanged* physical plane wave identifies a residual
set of references against the entire sound-soft competitor class.
The mixed variation excludes even a locally persistent false crossing.
**What failed:** a single derivative only yields the real phase
condition (2), and in two dimensions the principal singularity alone
gives no contradiction. An exceptional reference need not preserve a
false crossing under perturbation; the argument neither rules it out
nor furnishes a counterexample. The Neumann shape derivative has a
different tangential boundary operator, not (1).
