# Common directional stretches separate a resonant pair under frequency retuning

Fix compact regular closed sound-soft solids \(K\subsetneq H\subset\mathbb R^n\), \(n\ge2\), with connected exteriors. Suppose their full far fields agree for the actual traveling plane at \(k,d\). For \(a\in\mathbb R^n\) use the same deformation on both solids,
\[
          \Phi_{t,a}(x)=x+t\,a\, e^{a\cdot x}.
\]
Only its values near the solids matter. Cut off its velocity beyond a ball containing \(H\) to obtain an ambient diffeomorphism for small \(|t|\). For unbounded frequencies the allowed size of \(t\) may depend on the frequency band.

* For **every** \(a\ne0\), all sufficiently small nonzero \(t\) separate the deformed pair at the original \(k\), for **every** incident direction.
* Except on the zero set of a nontrivial real-analytic function of \(a\), no sequence of coincidences of the deformed pair can have \(t_j\ne0\), \(t_j\to0\), and \((k_j,d_j)\to(k,d)\). Both frequency and direction may be retuned. Good parameters occur in every open set of stretch parameters.
* Given the fixed pair and any compact positive frequency band, almost every \(a\) separates it at **every** frequency and direction in that band for all sufficiently small \(0<|t|\). A single full-measure set of parameters works band by band.

These are conditions on a possible pair at the original incidence. Applying a deformation requires changing both objects. The result does not turn the original column into a second measurement. Earlier localized shape variations select a wall patch and controls on it. The family here is fixed in advance, needs no wall parametrization, and works when the solids touch or their native walls are rough. [Earlier common-deformation compatibility condition](09-deformation.md) · [Directional affine wall pressures](../../Schiffer_Ansh/scratchpad/buried-affine-multipliers.md)

## The variation at a rough inclusion

Use the real Hilbert space
\[
 Z=\{v\in H^1(\mathbb R^n):v=0\ {\rm q.e.\ on}\ K,\quad
                               v=0\ {\rm a.e.\ outside}\ H\}.
\]
Write \(\mathcal E\) for its Dirichlet eigenspace at \(k^2\) in the \(L^2\) closure of \(Z\). It is finite dimensional by compactness of the mass embedding. Under a one-wave coincidence the difference of the two zero-extended physical totals belongs, through both its real quadratures, to \(\mathcal E\). It is compactly supported in \(H\) by exterior equality. Testing against \(Z\) uses the native weak equation on \(E_K\); the \(H\)-field and its gradient vanish almost everywhere on \(H\). These quadratures are independent because they agree on an open subset of \(H^\circ\setminus K\) with the real and imaginary parts of the smaller native total, which continue to the traveling wave plus a decaying field at infinity. Denote their real span by \(P\). [Supported variational space](319-incoming-channel.md#exact-winding-integer-for-the-variational-space-supported-in-the-difference)

The same identities hold for any nearby coincident configuration. Pulling back by its smooth diffeomorphism fixes \(Z\), including the quasi-everywhere condition. For \(X\) a smooth velocity on the containing ball the derivative of energy minus \(k^2\) times mass is the symmetric form
\[
 H_X(u,v)=\int \{(\operatorname{div}X)(\nabla u\cdot\nabla v-k^2uv)
      -\nabla u\cdot(DX+DX^\top)\nabla v\}.
\]
If \(t_j\ne0\) tends to zero and matching frequencies and directions approach \(k,d\), there is a single real number \(\mu\) such that
\[
                H_X(u,z)=\mu\int uz,\qquad u\in P,\ z\in\mathcal E.       \tag{1}
\]
Indeed the deformed physical solutions pulled back to a fixed reporting ball converge in \(H^1\): the form coefficients, the exterior Dirichlet-to-Neumann map on its fixed sphere and the incident loads converge in norm, and the two fixed direct problems have bounded inverses. This argument uses no wall regularity. A pulled-back matching quadrature \(u_j\) solves \(a_j(u_j,z)=k_j^2m_j(u_j,z)\). Subtract \(a_0(u_j,z)=k^2m_0(u_j,z)\) for \(z\in\mathcal E\). With \(z\) the nonzero limiting quadrature the mass pairing stays bounded away from zero, proving \(k_j^2-k^2=O(|t_j|)\). Extract a limit \(\mu\) of \((k_j^2-k^2)/t_j\). Dividing the subtracted identities by \(t_j\) gives (1), for both quadratures on the same sequence.

Put \(e=a/|a|\). For any real \(u\in\mathcal E\), the exact square for this velocity is
\[
                 -H_{X_a}(u,u)
        =2|a|^2\int\left|\partial_e(e^{a\cdot x/2}u)\right|^2.          \tag{2}
\]
Test the weak eigenvalue equation against \(e^{a\cdot x}u\), an admissible member of \(Z\), and integrate \(\partial_e(u^2)\) by parts in the whole space. This gives \(2|a|^2\int e^{a\cdot x}[(\partial_eu)^2-|a|^2u^2/4]\), equal to (2). The right side is strictly positive for every nonzero \(u\), since a compactly supported function with zero derivative in direction \(e\) vanishes. It is at least \(2|a|^2\pi^2 w^{-2}\int e^{a\cdot x}u^2\) if \(H\) lies in a slab of width \(w\) in this direction. Thus any possible retuning slope \(\mu\) in (1) is at most \(-2|a|^2\pi^2w^{-2}\min_H e^{a\cdot x}<0\). For a supposed sequence at fixed \(k\) a subsequence of directions converges to another initial coincidence by continuity of the direct problems. Equation (1) with \(\mu=0\) contradicts (2). This proves the first assertion. Even the choices \(a\perp d\) work at fixed \(k\); those stretches preserve \(d\cdot x\), and hence the imposed plane-wave value, pointwise.

## Why an unknown frequency shift cannot usually absorb the stretch

Take an \(L^2\)-orthonormal real basis \(u,v\) of \(P\), and put \(w=u+iv\). Extend \(H_X\) complex bilinearly. Scalar compression in (1) requires \(H_{X_a}(w,w)=0\), since \(\int w^2=0\). Set
\[
 T_{ij}=2\partial_iw\,\partial_jw-\delta_{ij}
                      \big(\nabla w\cdot\nabla w-k^2 w^2\big).
\]
This compactly supported complex \(L^1\) tensor gives
\[
       -H_{X_a}(w,w)
        =\sum_{i,j}\int a_i a_j e^{a\cdot x}T_{ij}(x)\,dx
        =\Big\langle\sum_{i,j}\partial_i\partial_j T_{ij},e^{a\cdot x}\Big\rangle.
                                                                         \tag{3}
\]
Its right side is entire in the components of \(a\), and is not identically zero. To see this, there is an open regular joint-zero patch of \(\partial H\) in \(E_K\) with material on one side and exterior on the other. In detail, take a path in \(E_K\) from an interior ball of \(H\setminus K\) to the outside of \(H\). The portion of \(\partial H\) in \(E_K\) lies in the analytic zero set of the smaller native total: where that total is nonzero the quotient of its equal exterior field, extended by zero in \(H\), by the native field is a binary local \(H^1\) function, hence constant. Regular closedness then forbids a boundary point in that neighborhood. Perturb the path transversely to the hypersurface strata of the analytic zero set, avoiding its locally finite strata of dimension at most \(n-2\). At a transition there is a smooth sheet with two sides of different membership; interior analyticity of the native total holds across it. Its normal derivative cannot vanish identically on an open subpatch by Cauchy uniqueness. [Chamber adjacency and the regular interface argument](../one-chamber-nested-reduction.md)

On the material side \(w\) is a nonsingular real-linear combination of the two native quadratures, packaged as a complex function; on the exterior side \(w=0\). Thus \(\partial_\nu w\ne0\) on a smaller subpatch. The bilinear stress is divergence free on the material side by Helmholtz and its boundary traction there is \(\nu(\partial_\nu w)^2\). On this patch the distribution tested in (3) acts on a local smooth \(\varphi\) as
\[
                    \int_{\partial H}(\partial_\nu w)^2\partial_\nu\varphi\,dS
\]
with \(\nu\) out of \(H\). This cannot vanish identically: prescribe an arbitrary smooth compactly supported normal derivative in a tubular chart. If (3) vanished for all real \(a\) in any open set, holomorphic continuation and Fourier uniqueness for compactly supported distributions would make this distribution zero. Consequently \(|H_{X_a}(w,w)|^2\) is nontrivial real analytic, and its zero set is null with empty interior. Outside it (1) is impossible.

For a fixed pair, potential initial matching frequencies lie in the discrete supported spectrum. At any such frequency the returned directions are finite: any finite set of distinct incident planes has complex-linearly independent native restrictions on an open ball of \(H^\circ\setminus K\), by exterior continuation and independence of their incoming angular atoms. These restrictions arise from different vectors of the same finite-dimensional eigenspace. There are therefore only finitely many exceptional zero sets to exclude in a compact frequency band. A failing sequence would accumulate at one of the initial coincidences and contradict (1). A countable exhaustion gives the band-by-band statement.

## A signed slope of the actual prescribed column

Write \(S_D=I+F_D\) in free-identity normalization with ordinary angular area. At a match put \(f=F_K\delta_d=F_H\delta_d\), \(u=U_K^0-U_H^0\), and let
\(\dot\Delta f=\partial_t[(F_{\Phi_{t,a}K}-F_{\Phi_{t,a}H})\delta_d]_{t=0}\).
Then every \(a\ne0\) satisfies the quantitative identity
\[
 \Im\left[\dot\Delta f(d)+
       \int_{S^{n-1}}\overline{f(\omega)}\,\dot\Delta f(\omega)\,d\omega\right]
  =\frac{|a|^2}{k|C_n|^2}
       \int\big|\partial_e(e^{a\cdot x/2}u)\big|^2>0,\qquad
 C_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}.                            \tag{4}
\]
In particular the two single-column responses already differ to first order, irrespective of multiplicity. On smooth strictly nested walls, \(2|a|^2\) times the weighted energy on the right is equivalently
\(\int_{\partial H}e^{a\cdot x}(a\cdot\nu_H)|q_H|^2-
  \int_{\partial K}e^{a\cdot x}(a\cdot\nu_K)|q_K|^2\),
where the normals point out of the solids and \(q\) is the physical conormal. This holds also for every real clock with its squared conormal and its own weighted energy. It orders a whole family of signed pressure moments beyond the affine moment at zero tilt.

For (4), work in fixed coordinates after pullback, with \(X_a=0\) on a neighborhood of the reporting sphere. Differentiating the fixed incoming problem and applying the outer Green identity gives \(2ik|C_n|^2\langle S_D g,\dot S_D g\rangle\) equal to the derivative of the bulk form tested on the undifferentiated field \(U_{D,g}\) in both slots; inner products are conjugate linear in their first slot. The derivative of the solution has zero incoming amplitude and the Hermitian interior form cancels. Smooth input densities can approximate the point mass since both the native and differentiated response maps have smooth angular kernels. At a match the two outer fields agree, and the zero-extended \(H\)-field and the difference \(u\) have disjoint gradients and values almost everywhere. Subtract the two bulk derivatives and apply the Hermitian version of (2). This gives \(2ik|C_n|^2\langle\delta_d+f,\dot\Delta f\rangle=-2|a|^2\|\partial_e(e^{a\cdot x/2}u)\|_2^2\), proving the sign and normalization. [Green flux for a fixed incident plane](319-incoming-channel.md#an-interpolation-for-every-nested-last-pair)

Ordinary affine velocities can miss this phase-splitting information. For example take the planar entire wave \(J_m(kr)e^{im\theta}\), \(m\ge2\), at two distinct positive zeros of its radial factor. Its quadratures are orthogonal and equally normalized on the resulting annulus. The bilinear squared normal derivative on either circle has angular order \(2m\), while every affine normal velocity has orders at most two. Hence all affine \(H_X(w,w)\) vanish. Formula (3) still detects the regular wall distribution with the exponential velocities. This example is a genuine returning angular superposition on two disks; their data for an individual traveling plane differ.
