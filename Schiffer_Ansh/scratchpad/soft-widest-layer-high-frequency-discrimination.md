# A variable-width shell excludes one-wave collisions through arbitrarily many resonances

Fix a compact smooth embedded connected hypersurface \(\Gamma=\partial K_0\subset\mathbb R^n\), \(n\ge2\), bounding an admissible reference solid. Its curvature, topology and diameter are otherwise unrestricted. In its fixed tubular neighborhood write \(K_f\) for the filled solid obtained by moving \(\Gamma\) by signed distance \(t=f(s)\) along its outward normals. Let \(h>0\) be a smooth function on \(\Gamma\) with a unique nondegenerate maximum \(H\) at \(p\). Define \(V=\pi^2/h^2\), \(V_0=\pi^2/H^2\). The Euclidean harmonic oscillator on \(T_p\Gamma\) with potential \(\frac12\operatorname{Hess}_\Gamma V(p)[y,y]\) has ordered eigenvalues \(\mu_1,\mu_2,\ldots\), counting multiplicity.

Choose a positive integer \(m\) and suppose \(\mu_1<\cdots<\mu_{m+1}\). In a planar shell this is automatic for every \(m\). Choose \(\beta>0\) so that
\[
   8\beta\pi^2/H^3 < \min_{1\le j\le m}(\mu_{j+1}-\mu_j).
\]
For all sufficiently small \(\epsilon>0\), let **any** admissible sound-soft obstacles \(K,D\) satisfy the two independent material sandwiches
\[
 K_{-\beta\epsilon^2}\subset K\subset K_{+\beta\epsilon^2},\qquad
 K_{\epsilon h-\beta\epsilon^2}\subset D\subset K_{\epsilon h+\beta\epsilon^2}.
\]
Closure inclusions suffice. These imply strict nesting for small \(\epsilon\). The actual walls need not be normal graphs and may oscillate rapidly, be nonanalytic or have more components than the reference. For every single traveling plane incidence, the columns of \(K,D\) differ at **every**
\[
          0<k^2\le \frac{V_0}{\epsilon^2}
                         + \frac{\mu_m+\mu_{m+1}}{2\epsilon}.              \tag{1}
\]
This range contains the first \(m\) *actual* shell Dirichlet eigenfrequencies, uniformly for all the sandwiches. In particular the argument does not depend on the chosen \(k^2\) missing the shell spectrum. The quantity \(k\,\operatorname{diam}K_0\) is arbitrarily large at its upper end. Rescaling the whole pair realizes arbitrarily large diameters in wavelengths at a preassigned positive frequency.

The prescribed geometry is directly constructible. Given any \(p\in\Gamma\), put \(h(s)=\pi/\sqrt{V_0+(s-p)^TB(s-p)}\) with a constant positive definite ambient matrix \(B\). The unique maximum is \(p\) and the half-Hessian of \(V\) there equals \(B\) restricted to \(T_p\Gamma\). Choosing its tangential eigenvalues to be distinct primes gives oscillator frequencies their rationally independent square roots and hence simple oscillator levels of every fixed order. If the reference is real analytic, the two reference graphs are analytic. The inner reference itself may be nonsymmetric and nonconvex, and the outer width need not follow any confocal coordinate family.

## 1. Comparison with two fixed smooth shells

The actual room \(A=D\setminus\bar K\) is bracketed by the smooth normal-coordinate shells between
\[
 \begin{array}{c|cc}
                 &t_\mathrm{inner}&t_\mathrm{outer}\\ \hline
 A_{\min} &+\beta\epsilon^2&\epsilon h-\beta\epsilon^2\\
 A_{\max} &-\beta\epsilon^2&\epsilon h+\beta\epsilon^2 .
 \end{array}
\]
Dirichlet eigenvalue monotonicity holds by zero extension even for many shell components. We prove for any fixed \(j\)
\[
 \epsilon\big(\lambda_j(A_{\max/\min})-V_0/\epsilon^2\big)
      =\mu_j\ \mp\ 4\beta\pi^2/H^3+o(1),                               \tag{2}
\]
with the minus sign for the wider shell. Every eigenvalue of the actual shell therefore lies between its two corresponding comparison eigenvalues. The first \(m+1\) limiting intervals are separated by the strict inequality on \(\beta\); thus the first \(m\) actual eigenvalues are simple, and the threshold in (1) lies strictly between the \(m\)-th and \((m+1)\)-th. All errors here attach to the two *fixed smooth envelopes*, independent of the arbitrary enclosed wall geometries.

If the single-wave obstacle columns agreed, \(U_K\) would vanish on \(\partial D\) by exterior radiation uniqueness and the soft boundary condition. On the nonempty open shell the real and imaginary parts of \(U_K\) would then be independent real Dirichlet eigenfunctions at \(k^2\). Any dependence on even one open component would propagate as a real Helmholtz identity throughout the connected exterior of \(K\), impossible for a traveling plane wave plus a decaying wave along rays at infinity. Thus a collision requires multiplicity at least two, which proves (1). In the boundary Born formulation, the same result forces the strictly positive mass \(\int_{\partial D}q|U_K|^2\) for every smooth \(q>0\), without solving either scattering problem. [Exact distorted Born test](soft-nested-distorted-born-and-single-wave-stopping.md)

## 2. Normal-coordinate and oscillator estimates

The two shells have a constant inner offset \(t_0=O(\epsilon^2)\) and width \(\epsilon h_\epsilon(s)\), \(h_\epsilon=h+\sigma 2\beta\epsilon\), where \(\sigma=+1\) for the wider shell. The normal-coordinate measure is \(J(s,t)\,d\sigma\,dt\), \(J=\det(I+t{\cal S}(s))\) with the signed shape operator in the convention \(\partial_s\nu={\cal S}\). Conjugate by \(J^{1/2}\). Integration by parts in \(t\) uses Dirichlet data on both endpoints; the normal kinetic energy becomes exactly \(\int|\partial_t v|^2\) plus a bounded potential, since \(\partial_t\log J,\partial_t^2\log J\) are uniformly bounded. This step removes a possible erroneous order \(1/\epsilon\) shift of the transverse threshold. The tangent energy has metric \((I+t{\cal S})^{-2}=I+O(\epsilon)\) and a zeroth-order connection \(\frac12\nabla_\Gamma\log J=O(\epsilon)\).

Set \(y=(t-t_0)/(\epsilon h_\epsilon)\) and conjugate the height measure by \((\epsilon h_\epsilon)^{1/2}\). Now the fixed \(L^2\) space is on \(\Gamma\times(0,1)\). The normal energy is \(\int|\partial_y w|^2/(\epsilon h_\epsilon)^2\). At fixed \(t\) the tangent derivative is \(\nabla_\Gamma w-(\nabla\log h_\epsilon)(y w_y+w/2)\) plus the preceding bounded multiplication. Use Cauchy's inequality with parameter \(\sqrt\epsilon\) on the cross term. The full form is bracketed above and below by
\[
 (1\pm C\sqrt\epsilon)\|\nabla_\Gamma w\|^2+
 \int\big[(\epsilon h_\epsilon)^{-2}\pm C/\sqrt\epsilon\big]|w_y|^2
                     \ \pm C\|w\|^2/\sqrt\epsilon .
\]
All these forms have the fixed product Dirichlet domain. The comparison forms separate in the height sine index. Indices at least two have energy \(\ge4V_0/\epsilon^2-O(1/\epsilon)\). For each fixed longitudinal index the first height band has energy at most \(V_0/\epsilon^2+O_j(1/\epsilon)\), as shown by the test functions below. Thus only its first height sine is relevant to (2).

After subtracting \(V_0/\epsilon^2\) and multiplying by \(\epsilon\), this first height comparison operator has the form
\[
 -(1+O(\sqrt\epsilon))\,\epsilon\Delta_\Gamma
   +\frac{V(s)-V_0}{\epsilon}
   -\sigma\,4\beta\pi^2/h(s)^3+O(\sqrt\epsilon),
\]
where the last error is a uniformly bounded multiplier of the stated order. To see its discrete low-level limit, put \(s=\exp_p(\sqrt\epsilon\,x)\). On each compact \(x\)-set the metric tends smoothly to the flat one and the central potential tends uniformly to \(\frac12\operatorname{Hess}_\Gamma V(p)[x,x]\). Trial subspaces from smooth compact truncations of the first oscillator eigenfunctions prove the min–max upper bound. For the lower bound any sequence of \(L^2\)-normalized functions of bounded rescaled form energy has at most \(C/A^2\) mass outside the ball of radius \(A\sqrt\epsilon\) about \(p\), by the unique nondegenerate minimum and compactness. There are uniform rescaled \(H^1\) bounds on each fixed coordinate ball. Apply local compactness to orthonormal low eigenvectors, then let \(A\to\infty\); mass tightness preserves orthonormality. Lower semicontinuity of the kinetic energy and the locally uniform nonnegative potential limit give the oscillator lower bound on their entire finite span by min–max. The smooth bounded correction tends in their quadratic forms to its value at \(p\). This proves (2) for both signs. The underlying localization phenomenon also occurs for straight variable-width strips. [Friedlander and Solomyak, narrow Dirichlet strips](https://arxiv.org/abs/0705.4058)

## 3. Growth of the excluded band and a full-shell calculation

In two dimensions the oscillator frequencies are \(\mu_j=(2j-1)a\) with \(a=\sqrt{V''(p)/2}\) in arclength. One fixed \(\beta<aH^3/(4\pi^2)\) works for every finite \(m\). Consequently the number of necessarily simple initial levels tends to infinity and the smallest possible collision wave number minus \(\pi/(\epsilon H)\) tends to \(+\infty\), uniformly across the two material sandwiches. In higher dimensions this last conclusion holds for noncommensurate oscillator frequencies when the two envelope errors are \(o(\epsilon^2)\). For designed planar profiles a stronger full relative bandwidth is possible by a uniform first-band comparison. [Planar proportional band](soft-planar-first-band-width-design.md)

The [full-shell Galerkin check](variable-width-oscillator-check.py) uses a nonsymmetric polar curve, a nonsymmetric width, the exact normal-coordinate kinetic and mass forms, periodic angular nodes, and transverse sine modes. At \(\epsilon=0.04,0.02,0.01,0.005\) the 161-node, six-height-mode values of the lowest shifted eigenvalue are \(0.56178,0.58808,0.60231,0.60972\), trending to \(0.61733\). At the smallest width the four shifted values are \(0.60972,1.83398,3.05992,4.28745\), compared with oscillator levels \(0.61733,1.85199,3.08665,4.32132\). Increasing the angular grid from 81 to 121 was important at the smallest width for the fourth mode (4.40391 versus 4.28747); the 161-node result gives an independent refinement. These are numerical checks; (1) uses the variational proof.

**What worked.** Localizing the transverse mode at a single widest point gives separated oscillator levels. Domain monotonicity then protects their simplicity against independent small material variations, even though each actual shell may have an intricate boundary. This contributes information at the eigenfrequencies where a first-eigenvalue bound alone stops.

**Limit.** The threshold in (1) depends on the chosen reference and on the number of shell levels to control. The argument does not assert simple spectrum throughout all higher transverse bands or distinguish every buried rival of an otherwise unconstrained single shape.
