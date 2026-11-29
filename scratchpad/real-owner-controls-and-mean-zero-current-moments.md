# Real shape control of the detached wall's normal current

Let \(K\) be the union of the native sound-soft obstacles and \(U\) the total field of the prescribed traveling plane. Let \(x_\theta=r(\theta)e_r(\theta)\) be a positive radial graph enclosing a source-free fluid disk, parametrized by a nondegenerate branch of radial minima of \(|U|^2/2\). Derivatives with a subscript \(\theta\) on \(U\) are taken at fixed radius. Set \(p=U_r(x_\theta)\), assume \(p\ne0\), and set \(e=p/|p|\), \(s=\operatorname{Im}(\bar e U)\). The radial minimum gives \(U=i s e\) at \(x_\theta\). All formulas are unchanged on using dimensionless polar coordinates \(kr,\theta\) consistently; the normal current times arclength is invariant under dilation in two dimensions.

## A scalar residual with an identically zero Fourier mean

Use the negative outward normal current density per unit angle
\[
 J(\theta)=-\operatorname{Im}\!\left[\overline U
      \left(r U_r-\frac{r'}r U_\theta\right)\right]_{x_\theta}.
\]
For every actual native solution its ordinary angular mean vanishes. Indeed \(\nabla\cdot\operatorname{Im}(\bar U\nabla U)=0\) throughout the enclosed disk. If \(\beta'=\operatorname{Im}(p'/p)\) along the graph, direct differentiation of \(U(x_\theta)=ise\) gives
\[
       J=A s+B s^2,\qquad
       A=(r+r'^2/r)|p|,\qquad B=(r'/r)\beta'.                  \tag{1}
\]
This identity uses the *partial* angular derivative in the current and the *total* angular derivative in \(\beta'\).

A vanishing \(J\) everywhere is equivalent to a silent graph, even without an assumed sign of \(A+Bs\). At any extremum of \(r\), \(B=0\) and \(A>0\). Thus \(J\equiv0\) implies that \(s\) has at least one zero. Its zero set is closed and it is open because \(A+Bs>0\) near any zero of \(s\). The graph is connected.

There is also an a posteriori bound with no prior smallness assumption on \(s\). If \(a=\min A>0,\ b=\max|B|\), and \(\|J\|_\infty\le\delta<a^2/(4b)\), then
\[
        \|U(x_\theta)\|_\infty=\|s\|_\infty
        \le\frac{2\delta}{a+\sqrt{a^2-4b\delta}}.                \tag{2}
\]
At an extremum of \(r\), \(|s|\le\delta/a\). The inequality \(a|s|-b|s|^2\le\delta\) forbids the whole open interval between the roots of the quadratic, so continuity keeps \(|s|\) on its smaller branch. For \(b=0\) use \(\delta/a\) directly. Consequently nulling the \(2N\) ordinary sine/cosine moments of \(J\) at modes \(1,\ldots,N\) bounds the entire wall residual via (2) and any bound on \(\sum_{|m|>N}|\widehat J(m)|\). There is no zero-mode equation to solve. In contrast the mean of the unweighted signed \(s\) is not generally zero.

At the [stored thirteen-owner geometry](counterexample_peripheral_exact_doublet_candidate.json), direct native point-source solves with 64 and 80 sources per owner and 620 angles gave the following in \(kr\) units. The trial insertion only seeds the radial Newton search. These are numerical estimates of the constants; they do not enclose the continuum solution.

| Sources/owner | \(\min A\) | \(\max |B|\) | Minimum radial curvature of \(|U|^2/2\) | \(\max|J|\) | \(\max|s|\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 4.9952434 | 0.0009429244 | 1.7013137 | 0.0001261859 | 0.00001387309 |
| 80 | 4.9952430 | 0.0009429242 | 1.7013134 | 0.0001261863 | 0.00001387317 |

The angular mean of \(J\) was below \(2\times10^{-19}\) in absolute value on both meshes. Mode 13 carried 91.73% of its squared norm.

## Physical shape derivative and an adjoint rank test

A real displacement \(h\) along the normal \(\nu_K\) into the fluid on each owner gives the Eulerian derivative \(V\) of the total field. This derivative is the outgoing Helmholtz solution with boundary data \(-h q\), where \(q=\partial_{\nu_K}U\). In terms of the outgoing Dirichlet Green function \(G^+_K\) with source \(-\delta\), put \(B_y(x)=\partial_{\nu_K(y)}G_K^+(x,y)\). Green's identity gives
\[
                   V(x)=-\int_{\partial K}h(y)q(y)B_y(x)\,dS_y .
\]
An owner's radial height velocity must first be multiplied by \(e_r\cdot\nu_K\) to obtain \(h\). Smooth domain pullback to a fixed truncated exterior with its exact outgoing DtN supplies differentiability on a neighborhood with a bounded inverse. Separation between the owners and the trial graph gives all required interior field derivatives. [Kirsch, The domain derivative and two applications in inverse scattering theory](https://doi.org/10.1088/0266-5611/9/1/005)

At a radial minimum
\[
         \dot s=\operatorname{Im}(\bar e V),\qquad
         \dot r=-\frac{\operatorname{Re}(\bar p V+\bar U V_r)}
                         {|p|^2+\operatorname{Re}(\bar U U_{rr})}.             \tag{3}
\]
In the first formula the term from radial motion projects to zero and the change of unit phase paired with \(U=i s e\) is real. This cancellation holds even when \(s\ne0\).

For a real smooth angular test \(\psi\), let \(L_\psi(U,r)=\int\psi J\,d\theta\). For a general perturbation \(V\), including a nonzero starting residual, its exact first variation is
\[
 \mathcal D_\psi[V]=
 -\int_{\Gamma}\psi\,\operatorname{Im}
       (\bar V\partial_\nu U+\bar U\partial_\nu V)\,dS
 -\int_0^{2\pi}\psi'(\theta)\frac{\dot r}{r}
       \operatorname{Im}(\bar U U_\theta)\,d\theta .                           \tag{4}
\]
Indeed extend the angular test smoothly into the disk with its radial derivative zero in a collar of the graph. Write \(L_\psi=-\int_P\nabla\psi\cdot\operatorname{Im}(\bar U\nabla U)\), differentiate the volume and use current conservation for the cross variation in its fixed-domain part. Formula (4) also shows \(D L_1=0\) exactly. For real owner velocities the adjoint row density on the physical walls is
\[
               K_\psi(y)=\mathcal D_\psi[-q(y)B_y].
\]
At a silent graph this simplifies to
\[
 K_\psi(y)=-\operatorname{Im}\left\{q(y)
         \int_0^{2\pi}\psi(\theta) A(\theta)\bar e(\theta)
                      B_y(x_\theta)\,d\theta\right\}.                          \tag{5}
\]
For a list of tests, existence of a full-row-rank derivative for unrestricted real owner speeds on specified open patches is equivalent to positive definiteness of the Gram matrix of these real row densities on those patches. Smooth supported controls follow by approximation of the \(L^2\) Gram duals. For prescribed finite shape coefficients instead integrate against their actual real normal velocity profiles and test the resulting finite matrix. Physical guard constraints must be included as additional rows, or the derivative restricted to their exact tangent kernel. Auxiliary loads introduced in a numerical bordered solve do not represent physical shape controls.

## The interior doublet imposes just one linear compatibility on signed traces

At an exact silent graph assume the central eigenvalue is a real doublet. The real and imaginary parts of the native field give its basis. Write \(q_c=q_1+iq_2=\partial_\nu U\) on the graph. There \(e=q_c/|q_c|\) since \(e_r\cdot\nu>0\). A regular interior Helmholtz perturbation \(V\) must satisfy \(\int q_j V\,dS=0\), \(j=1,2\). Conversely, to realize any **local** linearized signed trace \(g\) with \(\int |q_c|g\,dS=0\), seek boundary data \(w=q_c(a_0+i g/|q_c|)\) with \(a_0\) real. The four real solvability equations determine just the three integrals of \(a_0\) against \(q_1^2,q_1q_2,q_2^2\). The two prescriptions for its middle integral agree precisely under the displayed compatibility. The three real weights are linearly independent. A polynomial relation among them would constrain \(q_1/q_2\) to finitely many values on an arc where \(q_2\ne0\). A constant ratio on any arc contradicts boundary unique continuation for the corresponding real eigenfunction with zero Dirichlet and Neumann traces. A real Gram solve for \(a_0\) and the resonant Dirichlet Fredholm alternative thus produce \(V\) inside the chamber. Since \(|q_c|\,dS=A\,d\theta\), the compatibility is exactly the zero mean of the current variation. This characterizes interior solvability. Physical generation by remote *real* owner motions still requires the adjoint test (4)–(5).

## What would certify exact finite and infinite control

Let \(F_N\) collect the \(2N\) nonconstant moments of \(J\) through order \(N\), along with any fixed physical guard conditions. Parameterize real owner graphs in a Banach control norm \(X\) controlling at least \(C^2\). For one native geometry let \(R_N\) be a verified right inverse of \(D F_N\) and let \(H_N\) bound \(\|D^2F_N\|\) on the needed control ball. Use the same output norm to measure the residual \(b_N=F_N-F_N^{\rm target}\), the right inverse, and the derivative. Sufficient finite conditions are
\[
          2H_N\|R_N\|^2\|b_N\|<1,\qquad
          \overline B_X(0,2\|R_N\|\|b_N\|)
               \text{ stays in the verified neighborhood.}                    \tag{6}
\]
Apply the contraction \(y\mapsto y-[F_N(x+R_N y)-F_N^{\rm target}]\) on the ball of radius \(2\|b_N\|\) in output space. Its derivative has norm bounded by the left-hand factor in (6); its self-map bound follows from the Taylor remainder \(\tfrac12 H_N\|R_N\|^2\|y\|^2\). This proves exact finite-band equality of the *physical moments*. Small sampled moments, two numerical forward resolutions, or a positive computed singular value alone do not establish (6).

For successive bands, solve the entire nested vector through \(N+1\), including all earlier moments and guards. At an exact \(N\)-stage only the two new target components remain. As one concrete sufficient condition, on a common invariant neighborhood assume that their total norm is \(O(e^{-\sigma N})\), \(\|R_{N+1}\|\le C e^{\tau N}\), and \(H_{N+1}\le C e^{\eta N}\), with \(\sigma>2\tau+\eta\), \(\sigma>\tau\). For example a common complex angular strip with bounded analytic current gives exponential moment decay in an unweighted moment norm. The constants and strip width must be uniform on the actual neighborhoods used at each stage; \(C^2\) smoothness alone gives no such analytic estimate. For \(N\) large (6) then holds, and all ensuing corrections have summable \(X\)-norm. Their sum must fit inside a starting neighborhood with margins for owner disjointness, distance from the insert, star-shapedness, nonzero \(|U_r|\), nondegenerate radial minima, guard targets, and uniformly bounded exterior solution operators. A convergent limit in \(X\) preserves those margins and all finite physical moments. Every Fourier coefficient of its exact physical current then vanishes, giving a silent central wall by (1).

Even when each finite derivative is surjective the right inverses deteriorate in ordinary unweighted norms. On a separated analytic geometry, if the shape-to-current derivative maps the control unit ball to bounded functions on a strip of width \(\sigma_0\), its \(m\)-th moment row has norm \(O(e^{-\sigma_0 |m|})\). An unweighted right inverse for all rows through \(N\) must then grow at least like \(e^{\sigma_0 N}\). Thus using only the same analytic-strip bound for the residual and for its derivative will not verify the sufficient exponent inequality above. It calls for additional decay or structure of the actual newly generated moments, an improved nonlinear estimate, or a different control norm with explicit uniform bounds.
