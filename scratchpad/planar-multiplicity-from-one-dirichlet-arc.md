# Planar Dirichlet multiplicity from one regular boundary arc

Let \(C\) be a bounded connected open subset of the plane, with Dirichlet form domain \(H^1_0(C)\). Suppose that, in one neighborhood of a boundary point, \(C\) is one side of a \(C^{1,\alpha}\) arc, \(\alpha>0\). If an eigenvalue of \(-\Delta_C^D\) has exactly \(j\) eigenvalues strictly below it, counted with multiplicity, then its multiplicity \(m\) satisfies
\[
               m=1\ (j=0),\qquad m\le3\ (j=1),\qquad
               m\le 2j-1\ (j\ge2).
\]
In particular the third Dirichlet level, when strictly above the second, has multiplicity at most three. There is no constraint on the rest of the boundary or the number of holes. There is a second sufficient hypothesis for the **particular** eigenspace under study. Its full basis may extend as Helmholtz solutions to a common connected open set containing \(C\) and having one regular boundary arc on which all the extensions have zero Dirichlet trace. Under this hypothesis the same conclusion holds for \(C\) without a regular arc of its own.

The comparison theorem used below is Bérard and Helffer's estimate \(m(\lambda_i)\le 2i-3\) for \(i\ge3\) on a smooth simply connected plane domain with a smooth real Schrödinger potential. For \(j=1,\ m\ge2\), the same threshold also occupies index \(3\), so the third-level bound suffices. Ground-state simplicity on a connected open set treats \(j=0\). The older paper of Hoffmann-Ostenhof, Michor and Nadirashvili stated the \(2i-3\) bound for smooth fixed membranes. Bérard and Helffer's final version distinguishes the simply connected \(2i-3\) theorem from their \(2i-2\) estimate for general smooth domains. We apply only their simply connected theorem. [Bérard and Helffer, Theorem 5.1](https://arxiv.org/html/2202.06587) · [Final version and statement of scope](https://arxiv.org/abs/2202.06587) · [Hoffmann-Ostenhof, Michor and Nadirashvili](https://www.mat.univie.ac.at/~michor/eigenval.pdf)

## Products on the Dirichlet side

Fix an eigenvalue \(\lambda\) with real eigenspace \(E\). At a point \(p\) of the regular arc every nonzero real eigenfunction has, in a conformal coordinate flattening the wall, a leading term
\[
                  c r^s\sin(s\theta)+o(r^s),\qquad c\ne0,\ s\ge1.
\]
The coordinate map and its inverse have nonzero continuous derivatives through the arc. The transformed Helmholtz equation has bounded potential. Odd reflection of the zero-trace solution and even reflection of the potential give the planar interior finite-order expansion. Unique continuation on the connected open set ensures a nonzero function has a nonzero germ. The same proof applies to the jointly extended solutions in the second hypothesis. [Helffer, Hoffmann-Ostenhof and Terracini, Theorem 2.1 and proof of Theorem 2.3](https://www.numdam.org/item/10.1016/j.anihpc.2007.07.004.pdf)

The space of possible leading terms at a fixed order is one-dimensional. Successively taking the kernel of the leading coefficient therefore gives a real basis \(w_1,\ldots,w_m\) with distinct orders \(s_1<\cdots<s_m\). Its \(m(m+1)/2\) pairwise products \(w_iw_l\), \(i\le l\), are linearly independent as functions on \(C\). Indeed, an identity on \(C\) continues to the regular arc in the extension case by interior analyticity. Choose the least \(S=s_i+s_l\) appearing with nonzero coefficient in that identity. Divide by \(r^S\) and take the limit along fixed angles strictly inside the half-disk. The surviving terms are nonzero constants times
\[
              \sin(s_i\theta)\sin(s_l\theta)
                =\tfrac12\{\cos((s_l-s_i)\theta)-\cos(S\theta)\}.
\]
Among pairs with the same sum, their nonnegative differences are distinct, all strictly smaller than \(S\). Independence of these cosine frequencies on an interval forces all the chosen coefficients to be zero. Changing to any orthonormal basis \(u_1,\ldots,u_m\) preserves this product independence by congruence of symmetric forms.

It follows by duality that there are \(N=m(m+1)/2\) real smooth potentials \(W_\ell\) compactly supported in \(C\) such that
\[
         v\longmapsto
          \left[\int_C\left(\sum_{\ell=1}^N v_\ell W_\ell\right)
                              u_i u_l\right]_{i,l=1}^m
            \quad\text{is an isomorphism }\mathbb R^N\to{\rm Sym}(m).
\]
Otherwise a nonzero real symmetric matrix annihilates all these integrals even with arbitrary compactly supported smooth tests, giving an identity of products. This step uses products in the open fluid, so there is no need to control normal derivatives of deformed domains.

## Approximating the operator on a single smooth disk

Fix a disk \(B\) compactly containing \(\overline C\). Regard \(T=(-\Delta_C^D+1)^{-1}\) as acting on \(L^2(B)\) by restriction and zero extension. There are smooth nonnegative potentials \(V_n\) on \(\overline B\) such that
\[
                    T_n=(-\Delta_B^D+V_n+1)^{-1}
                       \longrightarrow T
               \quad\text{in operator norm on }L^2(B).
\]
Here is a construction valid even for slits of zero area. Exhaust \(C\) by nested smooth relatively compact open sets \(C_i\) whose union is \(C\). Such an exhaustion follows from regular sublevels of a smooth proper exhaustion function. Their form domains increase with dense union in \(H^1_0(C)\), by compactly supported smooth approximation. Their restricted and zero-extended resolvents converge strongly to \(T\) by orthogonal projection in the shifted energy norm.

For a fixed \(C_i\), take a smooth nonnegative function on \(\overline B\) zero precisely on \(\overline C_i\), for example a convergent smooth sum of nonnegative bumps covering its complement. Multiply it by an integer tending to infinity. The corresponding resolvent outputs are uniformly bounded in \(H^1_0(B)\) for bounded right-hand sides. Every weak limit vanishes almost everywhere outside \(\overline C_i\), hence belongs to \(H^1_0(C_i)\) after restriction by smoothness of \(\partial C_i\). Testing inside \(C_i\) identifies the unique resolvent limit. Rellich compactness gives strong convergence in \(L^2(B)\). In both approximations the outputs on the \(L^2\) unit ball are collectively relatively compact and the operators are selfadjoint. Strong convergence thus gives norm convergence. Indeed, for bounded right-hand sides converging weakly to \(f\), any strongly converging subsequence of outputs has limit \(Tf\) by testing against fixed vectors and using selfadjointness. Compactness of \(T\) gives the same limit for its outputs. A diagonal choice yields the displayed assertion.

## Restoring the complete eigenspace

Write \(W(v)=\sum_\ell v_\ell W_\ell\), using zero extension of these smooth tests to \(B\). For small real \(v\), set
\[
     T_n(v)=T_n[I+W(v)T_n]^{-1},\qquad
     T(v)=T[I+W(v)T]^{-1}.
\]
These are the shifted inverses after addition of \(W(v)\), also for the restricted operator. On a fixed sufficiently small parameter ball they converge in norm together with their first parameter derivatives, by the displayed inverse formulas and uniform Neumann bounds.

Isolate \(\tau=(1+\lambda)^{-1}>0\) in the spectrum of \(T\) by a small circle. Its spectral projections \(P_n(v),P(v)\) for these families are given by contour integration and converge uniformly together with their first derivatives after shrinking the ball. They all have rank \(m\) for large \(n\). Identify their ranges isometrically with \(E\) by projecting the original orthonormal basis and multiplying by the inverse square root of its Gram matrix. These isometries and their first derivatives also converge uniformly, since the matrices stay near the identity. In these bases form the real symmetric compressions \(M_n(v),M(v)\) of \(T_n(v),T(v)\). Then \(M_n\to M\) in \(C^1\), \(M(0)=\tau I\), and
\[
          dM(0)[v]=-\tau^2\,[\langle W(v)u_i,u_l\rangle]_{i,l=1}^m .
\]
The terms differentiating the moving isometry cancel at the scalar matrix by differentiation of orthonormality. Thus \(dM(0)\) is invertible.

For large \(n\) there is \(v_n\to0\) with \(M_n(v_n)=\tau I\) exactly. To see the uniform existence, use \(A=dM(0)\) and the maps
\[
                  v\longmapsto v-A^{-1}(M_n(v)-\tau I).
\]
On a small fixed closed ball their Lipschitz constants are at most \(1/2\); their values at zero tend to zero. They map that ball to itself for large \(n\) and their fixed points tend to zero. Consequently the **smooth** Dirichlet operator \(-\Delta_B^D+V_n+W(v_n)\) has eigenvalue \(\lambda\) with multiplicity \(m\) and exactly \(j\) smaller eigenvalues. Norm convergence and the two gaps bracketing the isolated block preserve the number above the block for the inverse operator, which equals the number below it for the differential operator. The final potentials may be signed, as permitted in the smooth-disk theorem.

Applying that theorem proves the claimed bounds. Product independence is needed for the full isolated eigenspace in this proof. If a continued physical family exhausts that eigenspace, a single Dirichlet arc on its common continuation suffices even when the particular chamber boundary has no identified smooth patch.
