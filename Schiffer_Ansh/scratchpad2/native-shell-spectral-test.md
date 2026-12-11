# A finite test on entire components of the planar double-resonance locus

Fix \(k>0\). Consider strictly nested pairs of filled planar \(C^2\) Jordan solids \(K\Subset D^\circ\), with shell \(\Omega=D^\circ\setminus K\). Impose the constraint
\[
                 \dim_{\mathbb R}\ker(-\Delta_\Omega^{\rm Dir}-k^2)=2.
\]
Use the \(C^2\) topology on the two parametrized embeddings. On **each connected component of this constraint containing any concentric circular annulus**, an open dense subset is distinguished by **every single traveling incident plane wave**. It has a certificate using only five complex symmetric matrices of size two, computed on an interior separating curve. If the annulus doublet has angular order \(m\ge1\), the highest derivative order needed is \(2m+3\), regardless of its radial index. In particular the first angular order needs derivatives only through order five. The nearby pairs in this statement must keep the exact double eigenvalue at the prescribed frequency.

The test applies also on components where density has not been proved. It removes the direction, backscatter and two unknown phase vectors from a necessary condition of the [rigid-motion flux calculation](../scratchpad/soft-shell-rigid-motion-flux.md). No wall derivative of order two or higher is required.

## 1. A binary resultant from five odd translation fluxes

Scale to \(k=1\). Choose a smooth Jordan curve \(\Sigma\) in the shell enclosing \(K\). Write
\[
  b(f,g)=\int_\Sigma(f\partial_\nu g-g\partial_\nu f)\,ds,\qquad
  P_{\pm p}=(\partial_1\pm i\partial_2)^p,\qquad
  B_l(f,g)=b(P_l f,g)
\]
for positive odd \(p\) and \(l=\pm p\), with \(\nu\) pointing out. These forms on the complexified eigenspace are independent of the separating curve. A common translation of both fields leaves \(b\) unchanged for small translations, by Green's identity on displaced curves. Differentiation transfers each derivative to the other entry with a minus sign. Antisymmetry of \(b\) then gives symmetry of \(B_l\).

If a plane wave \(I=e^{id\cdot x}\) gives identical complex columns, Rellich and continuation put the smaller solid's total \(U=I+w\) in the shell eigenspace. It is nonzero. Its scattered field \(w\) is outgoing. The flux between two outgoing solutions vanishes by taking the curve to infinity, and \(b(P_l I,I)=0\). By symmetry of the odd forms, with \(d=(\cos\theta,\sin\theta)\),
\[
            i^{-|l|}B_l(U,U)=2 b(I,w)e^{il\theta}.             \tag{1}
\]
This includes zero backscatter.

Fix an integer \(m\ge1\), set \(s=2m+1,\ r=s+2\), and use the five row indices \(-s,1,s,-r,r\). In any complex basis of the two-dimensional space put the coefficients of \(i^{-|l|}B_l(V,V)\) in the three monomials \(z^2,zw,w^2\) of its coordinates into row \(l\) of a matrix \(A\). Append the column
\[
        v_l(X,Y)= X^{(r+l)/2}Y^{(r-l)/2}.
\]
Let \(M_-,M_+\) be the determinants with the first three rows and respectively row \(-r,r\), including this last column. These are homogeneous binary forms of degree \(r\). The test is
\[
                         {\rm Res}(M_-,M_+)\ne0 .           \tag{2}
\]
Use the ordinary homogeneous Sylvester resultant. Under (1), at \((X,Y)=(e^{2i\theta},1)\), the appended column is a common scalar times the vector of phases. If the right side in (1) is nonzero the column lies in the span of the first three. If it is zero the first three columns have a nontrivial linear dependence. Either case forces both determinants to vanish, contradicting (2). A basis change multiplies the two forms by the same nonzero scalar, so the test is intrinsic. It even drops the nonlinear rank-one condition on the coordinates of the symmetric tensor.

## 2. Nonvanishing by an exact resonance-preserving deformation

Fix any angular order \(m\ge1\) and any radial index \(j\ge1\). Start with inner radius \(a\), and let \(b_0>a\) be the \(j\)-th subsequent zero of the order-\(m\) radial solution with value zero and slope one at \(a\). In this section the flux is denoted by \(b(\cdot,\cdot)\), the radius by \(b_0\). Write
\[
 R_n(t)=A_0J_n(t)+B_0Y_n(t),\qquad R_m(a)=0,\quad R_m'(a)=1,
\]
with the same real coefficients for all integer \(n\). Denote by \(L_n\) the order-\(n\) radial solution independently normalized to zero value and unit slope at \(a\). Thus \(L_{-n}=L_n\). Take \(a\) large with no other angular order resonant. The availability of these radii is checked below. The two modes are \(f_\sigma=R_m(t)e^{i\sigma m\theta}\), \(\sigma=\pm1\). Put \(q=R_m'(b_0)\ne0\).

Keep the inner boundary fixed and vary the outer radius to
\[
 b_0+\epsilon\cos\theta+c_0(\epsilon)
       +c_1(\epsilon)\cos(2m\theta)+c_2(\epsilon)\sin(2m\theta).
\]
There are real analytic corrections \(c_i=O(\epsilon^2)\) giving **exact** multiplicity two at energy one. Indeed the isolated spectral cluster in an analytic orthonormal frame gives a real symmetric two-by-two matrix. Its derivative at the scalar matrix is the Hadamard form, the negative integral of the normal displacement times the product of the two conormals. For a real sine-cosine basis the products span \(1,\cos(2m\theta),\sin(2m\theta)\). Thus the three controls give an invertible derivative, while \(\cos\theta\) gives zero. Apply the implicit function theorem. The spectral gap persists. [Related annular shape calculation](annular-pressure-jet-controls.md)

Use a differentiable moving basis starting at \(f_\sigma\). The Eulerian derivative \(g_\tau\) of the mode with sign \(\tau\) solves the same Helmholtz equation, with inner trace zero and outer trace \(-q e^{i\tau m\theta}\cos\theta\). In Fourier order \(n\ne\pm m\) its inner radial derivative is therefore
\[
           -q\,h_{n-\tau m}/L_n(b_0),\qquad
       h_{\pm1}=1/2,\quad h_l=0\;\;(l\ne\pm1).
\]
Components in the original eigenspace will not enter the computation. At the round shell all odd forms vanish by rotation through \(\pi\). For positive odd \(p\) put \(c_+=1,c_-=(-1)^m\). The Bessel derivative recurrence gives
\[
   P_p f_\sigma=(-1)^p c_\sigma R_{p+\sigma m}(t)
                              e^{i(p+\sigma m)\theta}.
\]
Consequently evaluating on the inner circle yields
\[
 b(P_p f_\sigma,g_\tau)
    = -2\pi a q(-1)^p c_\sigma
      \frac{R_{p+\sigma m}(a)}{L_{p+\sigma m}(b_0)}
        h_{-p-(\sigma+\tau)m}.                              \tag{3}
\]
The order \(p+\sigma m\) cannot be \(\pm m\). The derivative of \(B_p(f_\sigma,f_\tau)\) in the moving basis is (3) plus the term with interchanged signs \(\sigma,\tau\), by symmetry. For negative orders use conjugation, which exchanges \(f_+\) and \(f_-\).

For \(p=s=2m+1\), only the pair \((-,-)\) contributes, and its coefficient is nonzero because \(R_{m+1}(a)=-1\). For \(-s\) only \((+,+)\) contributes. For \(r,-r\) all terms vanish. In row \(1\) the mixed coefficient is a nonzero constant times
\[
      -\frac{1}{L_{m+1}(b_0)}-\frac{1}{L_{m-1}(b_0)} .
\]
Here \(R_{m-1}(a)=1\) and \(R_{1-m}=(-1)^{m-1}R_{m-1}\). As verified below the displayed sum is nonzero at large \(a\). Therefore \(A/\epsilon\) tends to a matrix with its first three rows invertible and last two rows zero. The two determinants formed with this scaled matrix tend to the same nonzero constant times \(Y^r,X^r\), respectively. Those forms have no common projective zero. By continuity (2) holds for every sufficiently small nonzero \(\epsilon\).

### Radial estimates and other resonances

On bounded intervals in \(u=t-a\), the function \(\sqrt{(a+u)/a}\,L_n(a+u)\) solves the equation with squared frequency \(1-(n^2-1/4)/(a+u)^2\), with initial data \(0,1\). Replacing the denominator by \(a^2\) costs \(O(a^{-3})\) in \(C^1\) by variation of constants for each fixed order. The zeros near \(j\pi\) are simple and hence
\[
 b_0-a=j\pi+(m^2-1/4)j\pi/(2a^2)+O(a^{-3}),\qquad
 L_n(b_0)=(-1)^{j+1}(n^2-m^2)j\pi/(2a^2)+O(a^{-3}).
\]
The two leading coefficients for \(n=m+1,m-1\) are proportional to \(2m+1,1-2m\), with nonzero sum. Their reciprocal sum is therefore nonzero at large \(a\). For every fixed nonnegative \(n\ne m\), the real analytic function \(a\mapsto L_n(b_0(a))\) is not identically zero by the same expansion. Analyticity on \(a>0\) follows from the radial ODE and the simple ordered zeros. Excluding countably many discrete zero sets still leaves arbitrarily large \(a\).

## 3. Propagation through the exact-doublet locus

The locus is locally a real analytic submanifold of codimension three. For completeness, nearby \(C^2\) embeddings can be extended to nearby \(C^2\) changes of variables by linear extension of displacements on each of finitely many boundary graph patches with a partition of unity. Take them equal to the identity on a chosen interior collar of \(\Sigma\). Pulled-back Dirichlet and mass forms are analytic in the parameters. Resolvent inversion on a separating contour and projection of a fixed real basis followed by Gram orthonormalization give a local analytic two-by-two cluster matrix. The same construction gives analytic interior jets on the constrained locus by interior elliptic estimates on the fixed collar. The Hadamard derivative is onto on any nonempty boundary patch. Otherwise some nonzero real quadratic form vanishes on the pair of real conormals there. On a smaller open set one conormal is nonzero, by boundary Cauchy uniqueness. The ratio is continuous and takes values in a finite set, so a nonzero linear combination has zero Cauchy data, a contradiction. Arbitrarily localized vector displacements test the pointwise quadratic form. The implicit function theorem applies. In each frame the resultant is analytic and its vanishing is independent of the frame. Thus on a connected component either it vanishes everywhere or its nonzero set is open dense.

The round annuli of fixed \(m,j\) may be separated along the radius axis by higher multiplicities. **No path through a higher multiplicity is needed.** For every nonresonant radius compute the differential \(A'(0)\) using (3) along the same \(\cos\theta\) variation with its local corrections. Its entries are meromorphic functions of the real parameter \(a>0\), meaning locally quotients of analytic functions, since only finitely many radial denominators occur. The determinant of the first three rows of this differential is nonzero at the large radii just constructed. It cannot vanish on any open interval, by clearing those finitely many denominators and applying analytic uniqueness on \((0,\infty)\). The last two rows are identically zero. At any given exact-doublet round annulus the spectral gap keeps all nearby round annuli on this branch in the same component. Choose one arbitrarily close with invertible first three derivative rows and apply the deformation there. This proves nonvanishing somewhere in each component as claimed.

**Scope.** The generic statement is conditional on retaining the double resonance itself. Ordinary perturbations that split it are unnecessary. On an unchanged shell (2) is a sufficient test only. The round shell itself fails it, since all five fluxes vanish there, despite ordinary one-wave uniqueness for disks. The argument does not establish that every connected component contains a round annulus or exclude all shells in the resultant zero set.
