# Opposite phase order on every pair of nearby chamber cuts

Let \(C\) be a bounded connected complex-nonzero chamber of a sound-soft field \(U\) for the one prescribed traveling plane \(p=e^{ikd\cdot x}\), in dimension \(n\ge2\). The argument uses \(U\in H^1_0(C;\mathbb C)\), the equation \(-\Delta U=k^2U\) and independence of the two real quadratures on \(C\). It applies at every obstacle size and every chamber winding. There is no regularity assumption on the chamber walls.

Fix a unit vector \(e\). Cut the chamber by two planes \(x\cdot e=s,s+h\), both strictly inside its interval of projection onto \(e\), where \(0<h<\pi/k\). Write \(\Gamma_-\) and \(\Gamma_+\) for their relatively open intersections with \(C\), and \(D=C\cap\{s<x\cdot e<s+h\}\). Call a cut pair \((x,y)\in\Gamma_-\times\Gamma_+\) communicating if the component of \(D\) adjacent to \(x\) is also adjacent to \(y\). These adjacencies are unique because each mark is interior to \(C\).

**Some communicating cut pair has \(\operatorname{Im}(\overline{U(x)}U(y))>0\), and another has the strictly opposite sign.** They may belong to different passages. Both inequalities persist on relatively open pairs of windows. The full unknown continuation in the slab, including any internal walls, must accommodate both orders.

For the incident-normal cuts \(e=d\) let \(\chi=\arg(\bar pU)\) with circular distance \(\operatorname{dist}_{S^1}\). At the quarter-wavelength spacing \(h=\pi/(2k)\) the bracket has the sign of \(\cos(\chi(y)-\chi(x))\). Thus one communicating pair has relative phases separated by **more than a right angle**, and another by less. This holds on every such pair of levels. For general \(0<kh<\pi\), the negative pair has relative-phase separation strictly greater than \(\min(kh,\pi-kh)\), since its physical bracket has the sign of \(\sin(kh+\chi(y)-\chi(x))\). Tilting the cuts retains the physical bracket rule with the known carrier difference \(kd\cdot(y-x)\).

Here is a consequence for which axial levels can hide the phase excursion. Let \(I\) be the projection interval of length \(L\), let \(h=\pi/(2k)\), and choose any fixed reference angle \(\beta\). Let \(B_\beta\subset I\) be the set of levels meeting \(\{x\in C:\operatorname{dist}_{S^1}(\chi(x),\beta)>\pi/4\}\). Every pair \(s,s+h\in I\) meets \(B_\beta\), so
\[
                         |B_\beta|\ge (L-h)/2.                         \tag{1}
\]
Indeed integrate \(1_{B_\beta}(s)+1_{B_\beta}(s+h)\ge1\) on the allowed lower levels. The set is open by interior continuity. Moreover \(L>\pi/k\) by the axial Dirichlet inequality and the strictly positive transverse derivative energy of a nonzero boundedly supported eigenfunction. In particular (1) forces positive axial measure at every size. This is a projection constraint on normalized phase. A phase on these cuts is the value on the native determination carrying the proposed chamber.

The full range of spacings forces a contiguous interval of defective cuts. Fix \(0<\theta\le\pi/6\), and let \(F\) be the levels where the entire chamber trace has \(\operatorname{dist}_{S^1}(\chi,\beta)\le\theta\). Put \(a=2\theta/k\), \(b=(\pi-2\theta)/k\). No two levels of \(F\) have separation in \([a,b]\): the opposite-bracket pair would require two phase values separated by strictly more than \(2\theta\). Since \(2a\le b\), the relation \(|s-s'|<a\) on \(F\) is transitive. Its classes have diameter at most \(a\), and their interval hulls are separated by gaps of length at least \(b\). Indeed a point of another class cannot lie between two points of one class and has distance greater than \(b\) from them both. Consequently **every axial interval of length \(\pi/k=a+b\) in the projection contains an open subinterval of length at least \(b/2\) on which every cut has a relative phase farther than \(\theta\) from \(\beta\)**. If the interval meets at least two classes, take the gap between consecutive ones. If it meets at most one, remove its hull, leaving at least \(b\) of total length in at most two pieces. For \(\theta=\pi/6\) this gives a run of length \(\pi/(3k)\) with a phase deviation exceeding thirty degrees on every plane. The witnessing points can change between different parts of the chamber.

## Why the transferred current cancels

In coordinates \((x',r)\) along and normal to the cuts, shift the lower plane to \(r=0\). Write \(S=\mathbb R^{n-1}\times(0,h)\) and use the form \(A(v,w)=\int_D(\nabla v\cdot\nabla\bar w-k^2 v\bar w)\). Dirichlet functions in \(D\) have vertical energy at least \((\pi/h)^2\|v\|_2^2\). Thus for a prescribed lift in \(H^1(D)\) there is a unique Helmholtz solution in its class modulo \(H^1_0(D)\). The comparison principle follows by testing with the positive part.

Let \(f_-,f_+\) be the two traces of the zero extension of \(U\), regarded also as functions of \(x'\). Choose a smooth real cutoff \(\eta(r)\) identically zero below and near the lower cut and one above and near the upper cut. On \(D\) let \(H_-,H_+\) be the solutions lifted by \((1-\eta)U,\eta U\), respectively. Then \(U=H_-+H_+\) on \(D\). The imaginary part of the global chamber equation tested with \(\eta U\) comes entirely from \(D\), since the cutoff is constant elsewhere. Therefore
\[
              0=\operatorname{Im} A(U,H_+)
               =\operatorname{Im} A(H_-,H_+).                          \tag{2}
\]
This proves the exact zero-flux statement for each chosen pair of planes without taking a trace of the current at an exceptional level.

For nonnegative smooth cut functions \(f,g\) compactly supported in the relative interiors of the lower and upper ports, let \(H_-[f],H_+[g]\) denote their one-sided lifts with zero trace elsewhere. The positive cross-transfer form is
\[
      K_D(f,g)=-A(H_-[f],H_+[g])
           =\int_{\Gamma_+}g\,\partial_{\rm in}H_-[f]\,dy'.
\]
The equality follows by taking a smooth upper lift supported near its port in the form. Each port has a flat smooth neighborhood on its fluid side. The inward derivative is nonnegative by comparison and strictly positive throughout every upper port that communicates with an open lower region where \(f>0\), by the strong maximum principle and Hopf's lemma. It is zero on components with no drive. Enlarging \(D\) to the full strip increases this derivative, by comparison followed by the boundary derivative at the upper plane. The weak comparison across the rough lateral wall uses the nonnegative full-strip solution and the zero Dirichlet condition of the restricted solution.

Equivalently \(K_D\) is a positive measure on ordered cut pairs, dominated by \(K_S(x'-y')\,dx'\,dy'\), where \(K_S\) is the translation-invariant empty-strip transfer kernel. Indeed for each interior upper point the positive functional \(f\mapsto\partial_{\rm in}H_-[f]\) is dominated by the corresponding functional in the full strip. Riesz representation and integration in the upper variable give the measure (measurability follows already from the smooth upper derivative for test functions). It gives positive mass to every open subrectangle of a communicating port pair and zero on the other pairs. In horizontal Fourier variables the full-strip multiplier is
\[
     c_h(\xi)=\frac{\sqrt{|\xi|^2-k^2}}{\sinh(h\sqrt{|\xi|^2-k^2})},
      \qquad c_h(0)=\frac{k}{\sin(kh)}.                               \tag{3}
\]
This follows by solving the scalar vertical Dirichlet equation after Fourier transformation, with the continuous value \(1/h\) at \(|\xi|=k\). The multiplier is smooth and rapidly decreasing on real Fourier space, has its maximum at zero, and its kernel is positive by comparison. In particular the positive bilinear form is bounded by \(c_h(0)\|f\|_2\|g\|_2\), also for absolute values.

To include the physical traces, approximate the zero extension of \(U\) by \(C_c^\infty(C)\) in \(H^1\). The cut traces converge in \(L^2\) on each fixed plane, the two cutoff lifts converge in \(H^1(D)\), and coercivity gives convergence of the corresponding homogeneous solutions. The kernel bound consequently extends the preceding representation to (2), which becomes
\[
          \iint \operatorname{Im}(\overline{f_-(x')}f_+(y'))\,
                              dK_D(x',y')=0 .                          \tag{4}
\]
There exists a communicating passage: take a path in \(C\) from below the lower cut to above the upper cut and retain the portion from its last lower hit before its first upper hit. If all brackets have one weak sign, (4) forces zero bracket on every communicating pair, by continuity on ports and the positive measure on every such open rectangle. On a communicating component both attached faces carry nonzero pressure, so all values on all of its attached ports lie in a single real line through zero. The rotated quadrature perpendicular to this line vanishes on both cuts of the component and is already Dirichlet on its chamber walls. Its restriction belongs to the component's Dirichlet space. For detail, first truncate its positive and negative parts above \(\epsilon>0\) in \(C\), then restrict to the component: the new internal boundaries are flat portions inside \(C\) where its continuous values are zero, and the inherited boundary has quasi-everywhere zero trace. Equivalently the chosen pieces are unions of components of the truncated open sign sets in \(C\), and the Dirichlet space splits over open components. Passage to the \(H^1\) limit as \(\epsilon\downarrow0\) gives the claimed restriction. The strip gap makes this quadrature identically zero there. Analytic continuation on \(C\) contradicts independence of its quadratures. This proves the strict two-sign assertion.

The qualitative rule includes \(h=\pi/k\). Enclose the horizontal projection of \(\bar C\) strictly inside a bounded rectangular box \(P\). The finite prism \(P\times(0,h)\) has first eigenvalue \(\lambda_1(P)+(\pi/h)^2>k^2\) even at that endpoint. Use that prism for domination in place of the full strip. Its cross kernel is bounded. Expand in the horizontal Dirichlet sine basis of the box; each normalized basis function is uniformly bounded and its multiplier is the expression in (3) at the square root of its horizontal eigenvalue. The positive prism gap removes the possible poles, and exponential decay at high orders gives absolute uniform convergence. The same proof gives both strict physical brackets. In particular at precisely half a wavelength each sign of the *relative* ordered bracket also occurs since the carrier difference is \(\pi\). The same finite-prism argument works for larger separations whenever the chosen enclosing prism still has first eigenvalue strictly above \(k^2\). Equations (3), (5) and (6) with the full-strip kernel use \(h<\pi/k\).

## A measured passage forces an amount of compensation

In two dimensions suppose a rectangle \(T=(0,\ell)\times(0,h)\), up to a translation and rotation, lies in the communicating fluid with both open end intervals inside \(C\). Suppose the physical bracket on the product of these two intervals is at least \(b>0\). Let \([q]_- =\max(-q,0)\). The opposite brackets must supply
\[
  \iint K_S(x'-y')\,[\operatorname{Im}(\overline{f_-(x')}f_+(y'))]_-\,dx'\,dy'
     \ \ge\ b\,\frac{\ell}{2}c_h(\pi/\ell).                           \tag{5}
\]
Restrict the positive part of (4) to the tube ends and multiply both test factors by \(\sin(\pi x'/\ell)\in[0,1]\). Domain comparison gives a lower bound by the transfer in \(T\), where separation of variables makes this \((\ell/2)c_h(\pi/\ell)\). The endpoint values of the sine are zero; smooth interior approximations, or the separated solution itself, justify the port test. The full strip dominates the negative contribution and gives (5).

The compensating points cannot all have arbitrarily large horizontal separation for prescribed trace norms. For \(0<\sigma<\sqrt{(\pi/h)^2-k^2}\) let \(b_\sigma=\sqrt{k^2+\sigma^2}/\sin(h\sqrt{k^2+\sigma^2})\). The kernel has \(\int e^{\pm\sigma z}K_S(z)\,dz\le b_\sigma\). To see this solve comparison on expanding finite rectangles with bounded nonnegative lower data truncated below \(e^{\pm\sigma x'}\) and zero data on the other faces. The positive supersolution is the exact separated solution
\[
    e^{\pm\sigma x'}\,
    \frac{\sin(\sqrt{k^2+\sigma^2}(h-r))}
         {\sin(h\sqrt{k^2+\sigma^2})}.
\]
Its top inward derivative at horizontal coordinate zero equals \(b_\sigma\). For each compact lower test, rectangular exhaustion converges to the full-strip solution by coercivity and density of compact tests, and the upper derivatives converge locally by odd reflection. Then increase the compact lower tests to the exponential. Young's inequality now bounds the part of the left side of (5) with \(|x'-y'|\ge R\) by
\[
            2b_\sigma e^{-\sigma R}\|f_-\|_2\|f_+\|_2 .               \tag{6}
\]
When this is smaller than the right side of (5), a negative communicating pair with horizontal separation less than \(R\) is compulsory: the same upper bound applies to the tail with \(K_D\), whose total negative contribution equals the positive one. The pair's absolute position can still be far from the reference rectangle. No slice norms are needed if a chamber-mass ceiling is known. Every plane trace satisfies
\[
   \|f_\pm\|_2^2\le \|U\|_2\|\partial_e U\|_2<k\|U\|_2^2.
\]
Indeed integrate the derivative of \(|U|^2\) toward the cut from both infinities on almost every normal line, take their signed half-difference and apply Cauchy–Schwarz after horizontal integration. The fixed-plane trace inequality also follows for every cut by approximation. If the horizontal projection of the chamber has length at most \(W\), then the total mass of \(K_D\) is at most \(Wc_h(0)\) by empty-strip domination. Subtract (6) from the right side of (5), then divide by \(Wc_h(0)\). Whenever positive, the result lower-bounds the supremum of the opposite bracket on communicating pairs of separation less than \(R\). This prevents arbitrarily small pressure at one of the two witnesses if the other pressure is bounded. An observed nonzero rectangle connected to a known chamber mark supplies the geometric input. Upper bounds for bracket defects on all possible occupied cuts give data-only exclusions when the cuts are accessible.

Earlier cap tests use positive propagation to a marked wall or ordering of multiple conormals. Here both drives are interior sections of the same globally zero-flux chamber. The vanishing self contribution in (2) forces a signed cross-cut cancellation that is absent for an independently prescribed strip experiment. A small hidden excursion and unresolved cut values remain possible; these necessary conditions do not establish unrestricted uniqueness. [Wall-to-section comparison](146-wall.md) · [Planar pressure order](149-phase-order.md) · [Local return of physical current](316-primitive-flow.md) · [Demodulated pressure on incident lines](317-relative-current.md)
