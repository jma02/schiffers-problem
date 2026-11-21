# Wavenumber transversality and pressure on an acoustic shell

Fix the incident direction \(d\) and two bounded \(C^2\) obstacles with connected exteriors. Both carry the same sound-soft or sound-hard condition. Use the far-field normalization \(u^s=r^{-(N-1)/2}e^{ikr}(F+O(r^{-1}))\) from Problem 1. Suppose the two columns \(F_1,F_2\) agree at \(k=k_*>0\).

## 1. A collision in one wavenumber is simple

**Proposition.** If the obstacles differ, the two \(C(S^{N-1})\)-valued derivatives \(\partial_k F_i\) at \(k_*\) differ. Thus the data consisting of one incident direction, the far-field column, and its first frequency derivative identify any admissible obstacle in all dimensions for either fixed boundary condition. The derivative is extra data.

Here is the argument. The total fields are differentiable in \(k\) locally about any positive \(k_*\), up to their own fixed walls on compact sets. For example, in the exterior Dirichlet problem one may use the combined single- and double-layer representation with fixed nonzero real coupling. Its boundary operator at \(k_*\) is invertible, and its kernel depends analytically in operator norm on \(k\) near \(k_*\). Analytic inversion gives the differentiated field and far field. For either boundary condition one can truncate on a fixed enclosing sphere with the exact outgoing Dirichlet-to-Neumann map and differentiate its invertible variational operator on the fixed domain. The spherical Hankel multipliers are analytic near \(k_*>0\), with uniform large-order bounds also on a complex neighborhood of \(k_*\). Interior and smooth-boundary elliptic regularity give continuous first spatial derivatives up to each \(C^2\) wall, for the original and differentiated fields. Writing \(B\) for the wall operator, \(u_i\) for each total field, and a dot for the \(k\) derivative,
\[
(\Delta+k_*^2)\dot u_i=-2k_*u_i,\qquad B\dot u_i=0\text{ on }\partial D_i .
\]
The incident wave is included in these derivatives.

By Rellich's lemma the original fields coincide in the unbounded joint exterior \(G\). There \(w=\dot u_1-\dot u_2\) solves the homogeneous Helmholtz equation and is outgoing. To verify the outgoing assertion, use the outgoing Green representation on a fixed enclosing sphere for the difference of the two scattered fields at variable \(k\). At \(k_*\) the undifferentiated Dirichlet and Neumann trace differences on the sphere both vanish. Differentiation of the kernel contributes zero. The remaining representation for \(w\) is the ordinary outgoing Helmholtz representation at \(k_*\) with differentiated Cauchy data. Its far field is \(\dot F_1-\dot F_2\).

Suppose this derivative difference were zero. Rellich and continuation would give \(w=0\) in \(G\). Define on each \(E_i=\mathbb R^N\setminus\bar D_i\) the Wronskian vector field
\[
V_i=\bar u_i\nabla\dot u_i-\dot u_i\nabla\bar u_i,\qquad
\operatorname{div}V_i=-2k_*|u_i|^2.
\]
The normal trace at its own wall is zero for either boundary condition. The fields \(V_i\) agree on \(G\). Integrate with a common smooth compact outer cutoff equal to one in a ball strictly enclosing both obstacles, once over \(E_i\) and once over \(G\). To justify the latter integration, insert a cutoff of the distance to \(\bar D_1\cup\bar D_2\) which rises from zero at \(\epsilon\) to one at \(2\epsilon\). Its gradient at almost every transition point is \(\epsilon^{-1}\) times the normal at a nearest point on an individual smooth wall. At a tie the gradients of the two distance functions agree almost everywhere on the tie set. Use that wall's own \(V_j\) in \(G\). By continuity of the individual fields and their gradients, their projected flux there is \(o(1)\) uniformly. The layer volume is \(O(\epsilon)\) by the two individual tubular neighborhoods. The cutoff error tends to zero. On subtraction the outer terms cancel, so \(\int_{E_i\setminus G}|u_i|^2=0\) for both \(i\). Different regular open obstacles would give an open subset of \(E_i\setminus G\) for at least one index. Unique continuation would then annihilate its traveling incident field. This proves the assertion for rough discrepancy components without spectral theory for an irregular Neumann region.

In particular, the difference of columns near a collision has norm \( |k-k_*|(\|\dot F_1-\dot F_2\|_\infty+o(1))\). For a fixed first datum with finitely many candidates, *every* sufficiently close distinct wavenumber separates them all with the original incident direction. Finiteness here is the extra input from the [single-wave finite-candidate argument](finitely-many.md).

**What worked.** The frequency derivative creates an inhomogeneous source proportional to the discrepancy field itself. Green's identity gives a strictly positive volume integral, including for hard walls.

**Where it stops.** The observation variable in the original problem ranges over the unit sphere at fixed \(k\). Tangential derivatives there do not differentiate the Helmholtz operator and do not produce the same source. For example a compactly supported source \(g=(\Delta+k_*^2)\psi\), \(\psi\in C_c^\infty\), has identically zero Fourier transform on \(|\xi|=k_*\), while its radial derivative there is \(-2k_*\hat\psi(k_*\omega)\). This tests the proposed inference from on-sphere analyticity alone. These sources need not be obstacle boundary sources.

## 2. An explicit time-delay identity for nested obstacles in three dimensions

Let \(N=3\), \(D_1\subset D_2\) with distinct volumes, \(k=k_*\), \(F=F_1=F_2\), and \(H=\dot F_1-\dot F_2\). Then
\[
4\pi H(d)-2ik\int_{S^2}H(\omega)\overline{F(\omega)}\,d\omega
=2k\int_{D_2\setminus\bar D_1}|u_1|^2\,dx>0.
\]
Thus one real scalar functional of the frequency derivative distinguishes the candidates and orders them by inclusion at the collision. In particular
\[
\|H\|_\infty\ \ge\
\frac{2k\int_{D_2\setminus\bar D_1}|u_1|^2}
{4\pi+2k\|F\|_{L^1(S^2)}}.
\]
Surface measure here is unnormalized.

Apply Green's identity separately on \(E_j\cap B_R\) to \((\dot u_j,\overline u_j)\), where the outer sphere encloses both candidates. The inner boundary gives zero by the common homogeneous wall condition for \(u_j,\dot u_j\). Subtracting the identities and using equality throughout \(E_2\) gives
\[
\int_{\partial B_R}(\partial_r w\,\bar u_2-w\,\partial_r\bar u_2)
=-2k\int_{D_2\setminus\bar D_1}|u_1|^2 .
\]
For the plane-wave part of \(\bar u_2\) the left side is exactly \(-4\pi H(d)\), by the exterior Green representation with \(\Phi=e^{ik|x-y|}/(4\pi|x-y|)\). For its scattered part the outgoing expansions and their radial derivatives give limit \(2ik\int H\bar F\) as \(R\) tends to infinity. The volume identity follows. The derivation integrates over smooth truncated individual exteriors, so the two actual walls may touch. For unordered candidates the right side becomes the signed difference of their integrals of intensity in the same enclosing ball, which can lack a sign. The coercive discrepancy proof in Experiment 1 continues to apply to unordered candidates. Related acoustic energy and wavenumber derivatives are treated by [Mao, Patel and Michielssen](https://arxiv.org/abs/2205.07347).

**What worked.** The measured common column supplies the weight in a scalar far-field pairing. The positive mass behind the outer wall gives an exact size for that pairing and its sign.

**Where it stops.** The volume on the right depends on the inner candidate. Containment alone provides no uniform positive mass for an entire varying obstacle class.

## 3. What pressure at the prescribed frequency detects

For nested obstacles and the common physical field described above set
\[
p_j=
\begin{cases}
|\partial_{\nu_j}u_j|^2 &\text{Dirichlet},\\
k^2|u_j|^2-|\nabla_\tau u_j|^2 &\text{Neumann}.
\end{cases}
\]
Write
\[
P_j(c)=\int_{\partial D_j} ((x-c)\cdot\nu_j)p_j\,dS .
\]
Then for every \(c\in\mathbb R^N\)
\[
P_2(c)-P_1(c)=2k^2\int_{D_2\setminus\bar D_1}|u_1|^2>0,
\quad
\int_{\partial D_2}\nu_2 p_2\,dS
=\int_{\partial D_1}\nu_1 p_1\,dS .
\]
For a derivation valid for either wall take the symmetric stress tensor
\[
T_{ab}=2\operatorname{Re}(\partial_a\bar u\,\partial_b u)
-\delta_{ab}(|\nabla u|^2-k^2|u|^2).
\]
The Helmholtz equation gives \(\operatorname{div}T=0\), and its wall traction is \(T\nu=p\nu\) for either boundary condition. Apply the divergence theorem to \(T(x-c)\) on each individual truncated exterior and subtract. The outer sphere cancels because the fields coincide there. The shell integral of the trace is \(\int [(2-N)|\nabla u|^2+Nk^2|u|^2]\). Subtracting the usual energy identities on the same two individual exteriors gives \(\int_{\rm shell}|\nabla u|^2=k^2\int_{\rm shell}|u|^2\). Together these give the displayed radial-pressure formula. Smooth inner collars or the weak divergence theorem justify the integrations with \(C^2\) walls. Varying \(c\) gives the vector equality. Testing with an infinitesimal rotation gives equal integrated torques, because \(T\) is symmetric. The strict radial-pressure inequality is a fixed-frequency exclusion test on a proposed wall if its independently evaluated pressure is too small. In \(N=3\), the pressure difference is \(k\) times the far-field pairing in Experiment 2.

**Check on signs.** In \(N=3\), the exact regular standing wave \(u(r)=\sin(kr)/(kr)\) has homogeneous Dirichlet walls \(ka=m\pi\), \(kb=n\pi\), \(b>a\). At radius \(r\) on either wall \(|u_r|=1/r\), so the pressure difference centered at zero is \(4\pi(b-a)\), equal to \(2k^2\cdot(4\pi/k^2)\int_a^b\sin^2(kr)\,dr\). Both vector forces are zero. This is an entire Herglotz wave, whereas the original incident plane wave is prescribed separately.

**What worked.** Dilation produces a strict pressure ordering even at one prescribed frequency. Translation and rotation moments provide checks on proposed boundaries.

**What failed.** Conservation of momentum and torque gives equal totals on the two walls. Replacing dilation by a rigid motion removes the volume term that supplies strictness. The standing-wave example satisfies all of these shell identities with two genuine walls.
