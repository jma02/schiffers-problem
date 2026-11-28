# Curvature at the first inward contact of a single wave

Let \(W\) be a verified bounded \(C^2\) sound-soft obstacle and \(K\Subset W^\circ\) a hypothetical \(C^2\) obstacle with the same full far field for the given \(k>0\) and traveling plane \(e^{ikd\cdot x}\). Assume their exteriors are connected. Let \(\delta=\operatorname{dist}(K,\partial W)>0\). Consider any closest pair \(a\in\partial W\), \(p\in\partial K\), and set \(n=(p-a)/\delta\). Use coordinates \(p=0\), \(z=x\cdot n\), \(s=x-zn\). Both walls have horizontal tangent plane. Locally their material lies above the graphs

\[
  \partial W:\ z=-\delta+f(s),\qquad \partial K:\ z=g(s),
  \qquad f(0)=g(0)=0,\quad Df(0)=Dg(0)=0 .
\]

Put \(A=D^2f(0)\), \(B=D^2g(0)\); these are real quadratic forms in the same coordinates. Then

\[
 I-\delta A>0,\qquad B\succeq A(I-\delta A)^{-1}.                 \tag{1}
\]

The germ of the measured total field in the open ball \(B(a,\delta)\) determines \(B\), including when no extension through \(p\) exists or both phase gradients vanish there. The hypotheses do not require convexity of either body, uniform reach, or a unique minimizing pair.

## Recovering the inner curvature from the free side

The ball \(B(a,\delta)\) is free of \(K\). Its overlap with the exterior of \(W\) fixes its native determination by Rellich uniqueness and continuation for \(K\). Choose a nonzero real quadrature \(u=\operatorname{Re}(cU)\), \(c\in\mathbb C\setminus\{0\}\). Each such quadrature is nontrivial because at infinity it is a nondecaying standing plane wave plus a decaying term.

There is a nonzero homogeneous harmonic polynomial \(P_m\), \(m\ge1\), such that \(u(x)=P_m(x)+o(|x|^m)\) and \(\nabla u(x)=\nabla P_m(x)+o(|x|^{m-1})\) uniformly on the local closed fluid side at \(p\). These follow by applying the boundary expansion of Kenig and Zhao to the harmonic lift \(e^{k\tau}u(x)\) on \(E_K\times\mathbb R\). Their finite frequency hypothesis at a fixed small radius holds by nontriviality (one can choose a radius with positive spherical mass). The leading polynomial of the lift is independent of \(\tau\): under scaling the factor \(e^{kr\tau}\) converges to one uniformly on compact sets, so the limiting values at \((x,\tau)\) and \((x,0)\) coincide on the open limiting half-space. The physical boundary trace gives \(P_m(s,0)=0\). The polynomial \(D(v)=\partial_n P_m(v,0)\) on \(n^\perp\) is nonzero as a polynomial, by harmonic Cauchy uniqueness on a plane. Both \(m\) and \(P_m\) are fixed by the measured germ on any open cone pointing strictly into \(B(a,\delta)\), by the leading scaling limit on that cone. [Kenig–Zhao, Theorem 1.1, including the gradient estimate (1.3)](https://doi.org/10.4171/RMI/1380)

For any real unit \(v\perp n\) with \(D(v)\ne0\), choose \(L>1/(2\delta)\) and set \(y_t=tv-Lt^2n\). The point \(y_t\) lies inside the measured ball for all sufficiently small \(t>0\). Then

\[
 \boxed{\quad B[v,v]=-2L-
       2\lim_{t\downarrow0}\frac{u(y_t)}{t^2\partial_nu(y_t)} .\quad} \tag{2}
\]

Indeed the ball's local upper graph is \(-|s|^2/(2\delta)+O(|s|^4)\). Thus \(g(tv)\ge -t^2/(2\delta)+O(t^4)>-Lt^2\) for small \(t\). The vertical segment from \(y_t\) to \((tv,g(tv))\) is fluid up to its top endpoint. Throughout it, \(z=O(t^2)\), so

\[
   \partial_nu(tv,z)=t^{m-1}(D(v)+o(1))
\]

uniformly. Integrating to the zero boundary value gives \(u(y_t)/\partial_nu(y_t)=(-Lt^2-g(tv))(1+o(1))\), which proves (2). This argument uses no second derivative of the field at \(p\). The admissible directions form an open dense subset of the tangent unit sphere. Their values determine a unique quadratic form. Each quadrature and each \(L\) must give that same form on their respective admissible directions. The recovery and the inequality \(B\succeq-I/\delta\) from the tangent ball alone also hold at a nearest point to any fixed free center, with \(\delta\) its distance from \(K\).

## Comparison with the verified outer wall

For all tangent vectors \(v,w\), compare \((tv,-\delta+f(tv))\) on the outer wall with \((tw,g(tw))\) on the inner wall. Their squared distance is at least \(\delta^2\). Its quadratic term gives

\[
 |w-v|^2+\delta\{B[w,w]-A[v,v]\}\ge0,\qquad
 \begin{pmatrix}I-\delta A&-I\\-I&I+\delta B\end{pmatrix}\succeq0 .
\]

Each diagonal block is positive definite, since any null vector of one block would have to lie in the kernel of the off-diagonal block. Taking the Schur complement proves (1). Moreover \(a\) is the unique nearest outer wall point to this particular \(p\). Every minimizing segment to \(p\) is perpendicular to \(\partial K\) and approaches it along its single exterior normal. Its length and direction determine \(a\). Thus a point with two nearest outer wall points, or a pair with \(I-\delta A\) singular, cannot attain global clearance on any smooth inner rival.

There is a simpler computation whenever the measured field extends analytically through the trial contact. For each nonzero real quadrature let \(P_m,P_{m+1}\) be its homogeneous Taylor terms of degrees \(m,m+1\) (the second may be zero). The trace on the candidate's graph requires the polynomial identity

\[
  2P_{m+1}(s,0)=-\partial_nP_m(s,0)\,B[s,s].                    \tag{3}
\]

Substitute \((ts,g(ts))\) in the expansion and compare degrees \(m,m+1\), using \(g(ts)=t^2 B[s,s]/2+o(t^2)\). This determines \(B\) at any positive order \(m\) and tests that the quotient is a real quadratic form. In contrast, the one-sided formula (2) applies even at a terminal singularity of the measured germ.

## An upper bound on rival clearance from the prescribed field

Let \(T\) be the supremum of depths \(t\) for which the verified total extends single-valuedly to \(\{x:\operatorname{dist}(x,E_W)<t\}\). Every strict rival has \(\delta\le T\), since the entire collar of depth \(\delta\) is contained in \(E_K\). For a trial \(0<r<T\), consider \(a\in\partial W\), \(n\) the inward normal of \(W\) there, and \(p=a+rn\). Discard pairs unless \(\operatorname{dist}(p,E_W)=r\) and \(a\) is its unique nearest outer wall point. A true clearance \(r\) must leave at least one pair with joint zero at \(p\), horizontal trace \(P_m(s,0)=0\) for each quadrature, common quadratic form in (3), and inequality (1) with \(r\) in place of \(\delta\). All these tests use the verified continuation and \(\partial W\).

At the endpoint \(r=T>0\), a point \(p\) of depth \(T\) where the collar field fails to extend from its local side must belong to \(\partial K\) if \(\delta=T\). Otherwise \(p\in E_K\) and the native field there extends the collar field, or \(p\in K^\circ\) and a small displacement toward a nearest wall point gives a material point of depth less than \(T\). **Every** such terminal must therefore have a unique nearest outer wall point and satisfy (1) and the one-sided test (2) with the polynomial and gradient limits of the measured branch. Failure at even one terminal forces \(\delta<T\). If compatible trial pairs have already been excluded on \((r_0,T)\), this improves the bound to \(\delta\le r_0\); with \(r_0=0\) it excludes every strictly buried rival. There is no general argument here that a terminal or an earlier trial pair must fail. A zero sheet meeting all these local tests still needs a global physical closure.
