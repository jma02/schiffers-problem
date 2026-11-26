# Wall sign counts at an asymmetric cavity doublet

Let \(P\) be a smooth bounded planar Jordan domain. Suppose \(k^2>0\) is a double Dirichlet eigenvalue. Take a real orthonormal eigenbasis \(f,g\) and write its outward conormal pair along the counterclockwise boundary as \(q=\partial_\nu f+i\partial_\nu g\). Assume, after orienting the basis, that
\[
                 W(s)=\Im\big(\overline q(s)\partial_s q(s)\big)>0
                 \qquad(s\in\partial P).
\]
In particular \(q\) has a positive integer winding number \(n\) about zero. Positivity up to a choice of orientation, and the absolute winding, are independent of the real basis. A real change of basis multiplies the oriented area of each pair \((q,\partial_s q)\) by its determinant.

Consider smooth enclosing Jordan obstacles \(D_j\) and smooth sound-soft rivals \(K_j\Subset D_j^\circ\) with connected exteriors, all in a fixed ball. Suppose the zero-extended Dirichlet spaces of \(L_j=D_j^\circ\setminus K_j\) converge in the sense of Mosco to \(H^1_0(P)\). This means weak limits of bounded-energy sequences lie in the limit space, and each limit function has a strongly \(H^1\)-convergent recovery sequence. Material may penetrate \(P\), and its complement may extend far outside \(P\).

If these nested obstacles match for one prescribed traveling plane wave along \(k_j\to k\), then for all sufficiently large \(j\) **every real phase of the outer conormal has at most \(2n\) strictly alternating cyclic samples**. Here the count is the largest even length of a cyclic list with alternating strict signs. A list of \(2n+2\) from a single real phase of the enclosing obstacle's forward solution excludes that member of the list. This is a sequential theorem about all sufficiently advanced members, with no explicit threshold in a Mosco distance. The directions may vary arbitrarily.

## A collar of closed curves in the reference cavity

Write \(U=f+ig\), \(J=\Im(\bar U\nabla U)\), and \(J=\nabla^\perp H\). Zero extension gives a global divergence-free current and a single-valued stream function \(H\) by subtracting the two weak Dirichlet equations tested with \(g\phi\) and \(f\phi\). On the wall \(J=0\) and \(H\) has a constant value. In arclength and inward-distance coordinates \((s,t)\), Taylor expansion gives \(U=-tq+O(t^2)\), also after one tangential differentiation. For the unit tangent the metric factor is \(1+O(t)\), giving
\[
                        J\cdot\tau=t^2W(s)+O(t^3).
\]
Changing the sign convention for \(H\) if necessary, its inward derivative is positive throughout a sufficiently thin open collar. The levels near the wall value there are smooth closed graphs \(t=t(s)\), nested around a common interior core, with \(U\ne0\). On each level the argument of \(U\) varies strictly monotonically because \(J\) is tangent and nonzero, and the derivative in its direction is \(|J|/|U|^2\). Each graph carries winding \(n\) in absolute value by the boundary expansion.

## Transferring the curves to the actual fluid

At a match the two physical quadratures are independent shell eigenfunctions. Independence follows by boundary continuation and the two independent incident quadratures at infinity. Choose an orthonormal real basis of their span. After taking a subsequence and a constant orthogonal basis change, Mosco compactness and the eigenfunction energy identities give strong \(H^1\) convergence to \(f,g\). In two dimensions the currents converge strongly in \(L^{4/3}\) and normalized stream functions in \(W^{1,4/3}\). In collar coordinates \((s,H)\), select a pair of bracketing reference level curves in two disjoint thin bands. On almost every curve of these bands a further subsequence of the stream functions converges uniformly by the one-dimensional Sobolev embedding. Choose levels \(a<b\) strictly between the corresponding limiting stream values.

In the annulus between the two bracketing curves, every regular level of the actual stream with height in \((a,b)\), apart from the wall constants, contains a closed curve enclosing the inner bracket. All these curves are in fluid, and the phase of the actual eigenpair is strictly monotone on each. Coarea integrates their total absolute winding over the heights. Its value converges to \(n(b-a)\), since the reference has one loop of winding \(n\) per height. In detail the integrand on the annulus before coarea is
\[
       (2\pi)^{-1}\mathbf1_{\{a<H_j<b\}}\,|J_j|^2/|U_j|^2 .
\]
It converges in \(L^1\) by convergence in measure and the uniformly integrable bound \((2\pi)^{-1}|\nabla U_j|^2\). Use zero where \(U_j=0\). The reference boundary heights have area-zero preimages in this annulus. Since winding is integer valued, for all sufficiently large \(j\) some enclosing fluid loop has absolute winding at most \(n\). **The same loop works for every real physical phase**, since each phase is some linear projection of the orthonormal pair. [Global current, regular values and coarea details](all-wall-phases-for-a-perforated-disk-limit.md)

Take the original bracketing curves close enough to the reference wall that the part of \(P\) outside the inner bracket has first Dirichlet eigenvalue above \(k^2\), by Faber–Krahn and the vanishing area of thin collars. In the actual shell outside the chosen loop there is a corresponding strict lower bound for large \(j\). Otherwise normalized low-energy tests, extended by zero across the loop, converge strongly in \(L^2\) on a subsequence to a function of mass one supported in the limiting thin collar with Rayleigh quotient at most \(k^2\). The Mosco weak-limit condition and the fact that each selected loop encloses the inner bracket give the zero traces on both sides of the limiting collar. The loop also lies inside the Jordan wall \(D_j\), which encloses its entire filled interior. Each alternating list on that wall can therefore be routed along disjoint same-sign paths to the loop, preserving cyclic order. A nondegenerate real projection along the loop has twice its absolute winding in simple zeros. This proves the bound along the subsequence. Choosing a violating subsequence at the outset proves the full sequential assertion. [Sign paths and cyclic order](sign-changes-from-a-pocket-to-the-measured-wall.md)

## Asymmetric analytic examples at any disk doublet

Choose any disk radius \(R\), angular index \(\ell\ge1\), and radial index \(b\ge1\), and put \(k=j_{\ell,b}/R\). There are noncircular, strictly convex analytic pockets arbitrarily close to that disk for which **the same \(k^2\) is an exact double eigenvalue and \(n=\ell\)**. These pockets have trivial Euclidean symmetry.

Prescribe their support function, with normal angle \(\theta\), by
\[
 h=R+A_0+A_c\cos(2\ell\theta)+A_s\sin(2\ell\theta)
       +\epsilon\{\cos(m\theta)+\cos((m+1)\theta+\delta)\},
 \qquad m>2\ell,\quad\delta/\pi\notin\mathbb Q .
\]
For sufficiently small parameters, \(h+h''>0\) and \(h\nu+h'\tau\) is a strictly convex analytic Jordan curve. Pull the isolated rank-two eigenvalue cluster back to the reference disk by smooth spatial diffeomorphisms analytic in the four parameters. A Riesz projection and orthonormalization of the projected disk basis give a real analytic symmetric two-by-two matrix representing this cluster. At the disk the matrix is \(k^2I\). Its derivative for normal wall speed \(v\) has entries \(-\int v\,q_iq_j\,ds\) in the real disk basis. This follows by differentiating the pulled-back weak form minus \(k^2\) times the mass form and using the two homogeneous boundary conditions. Frame-change terms cancel at a scalar matrix. [Multiple-eigenvalue Hadamard variation](https://arxiv.org/abs/2309.00273)

The disk conormals are \(c\cos(\ell\theta),c\sin(\ell\theta)\) for the same \(c\ne0\). The three control speeds \(1,\cos(2\ell\theta),\sin(2\ell\theta)\) independently vary the trace, diagonal difference and off-diagonal entry. The implicit function theorem supplies \(A_0,A_c,A_s\) making the matrix exactly \(k^2I\) for each small \(\epsilon\). Elliptic boundary regularity on the smooth pullbacks gives \(C^1\) convergence of both conormals. At the disk \(W=c^2\ell/R>0\), so this strict inequality persists and the winding stays \(\ell\).

The first Fourier coefficients of \(h\) vanish, so the Steiner point is the origin. Every rigid symmetry therefore fixes the origin. If \(\epsilon\ne0\), the two preserved frequencies \(m,m+1\) exclude every nonidentity rotation. Reflection about an axis at angle \(\alpha\) would require \(m\alpha\in\pi\mathbb Z\) and \((m+1)\alpha+\delta\in\pi\mathbb Z\), which are incompatible. Thus symmetry plays no role in the sign bound. In particular the allowed wall variation can remain equal to two for \(\ell=1\) at arbitrarily high radial index, even though the enclosed pocket has many lower eigenvalues.

One asymmetric pocket can retain any prescribed finite list of disk doublets with **pairwise distinct angular orders** \(\ell_i\), allowing their individual frequencies to shift. Use controls \(\cos(2\ell_i\theta),\sin(2\ell_i\theta)\) for each \(i\), and keep the two consecutive symmetry-breaking frequencies above them all. In disjoint neighborhoods of the original eigenvalues, impose the vanishing of the two traceless coordinates of each cluster matrix. Fourier orthogonality makes the control derivative block diagonal, with each two-by-two block invertible. The implicit function theorem now leaves every cluster double, and the conormal windings remain \(\ell_i\) by continuity. Fixing one common target frequency in the preceding construction used the additional constant control.
