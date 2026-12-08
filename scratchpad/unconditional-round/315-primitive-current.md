# Winding two forces a nonvanishing current in the whole chamber

Suppose a planar native obstacle fits in a disk of radius \(R\) with \(kR\le2.367\) and a distinct rival produces its exact far field under one prescribed traveling plane. Use the bounded one-sided \(C^{1,\mathrm{Dini}}\) class with connected exterior. Scale to \(k=1\) and let \(Q\) be the five-mode polygon. There is a bounded complex-nonzero chamber \(C\subset Q\) of the native total \(U\). Let \(g(C)\mathbb Z\) denote the subgroup of windings of \(U/|U|\) on all loops in \(C\). If \(g(C)=2\), then
\[
       \lambda_3(C)<1=\lambda_4(C)=\lambda_5(C)<\lambda_6(C).
\]
Every real quadrature of \(U\) has exactly four sign domains in \(C\), and the current \(J=\operatorname{Im}(\overline U\nabla U)\) is nonzero at every point there. The opposite-cap component in this chamber already contains a loop of winding one or two, so \(g(C)\) is either one or two. A current stagnation observed in the nonzero fluid of this chamber therefore forces \(g(C)=1\). No regularity of the chamber wall or bound on its number of holes is needed. [Five-mode enclosure](231-list-two.md) · [Chamber forced by a rival](310-opposite-caps.md) · [Positive-pressure winding theorem](314-superlevel-winding.md)

## Three strictly lower eigenvalues and a threshold doublet

Write \(\rho=|U|\), and take the smooth square root \(\zeta=e^{i\varphi}\) of \(U/\rho\) on \(C\). Its existence follows from the even winding subgroup. Its own winding subgroup is \(\mathbb Z\), so it covers the phase circle. Only local real lifts of \(\varphi\) are used. Set \(T=\int_C\rho^2|\nabla\varphi|^2\), a finite positive number. Zero current throughout an open ball would make the phase constant there. A real quadrature would then vanish throughout the connected native exterior, contradicting its nondecaying incident term at infinity. This also proves independence of the two real quadratures on \(C\).

The measure \(\rho^2|\nabla\varphi|^2\,dx\) pushes forward under \(\varphi\) to \(T\,ds/(2\pi)\). Indeed, testing \(\operatorname{div}(\rho^2\nabla\varphi)=0\) with a smooth periodic function of \(\varphi\) gives zero integral against its derivative. One may insert a cutoff equal to zero through \(\rho=\epsilon\) and one above \(2\epsilon\). Its differentiated term is bounded by a constant times \(\int_{0<\rho<2\epsilon}|\nabla U|^2\to0\). For every smooth periodic complex profile \(F\), the amplitude equation \(-\Delta\rho=(1-4|\nabla\varphi|^2)\rho\) now gives
\[
 \int_C\bigl(|\nabla(\rho F(\varphi))|^2-|\rho F(\varphi)|^2\bigr)
          =\frac{T}{2\pi}\int_0^{2\pi}\bigl(|F'|^2-4|F|^2\bigr)\,ds .   \tag{1}
\]
Test the amplitude equation against \(\rho|F(\varphi)|^2\) with the same cutoff, then expand the gradient. The trial belongs to \(H^1_0(C)\) since \(|\rho F|\le\|F\|_\infty\rho\) and its gradient is bounded by a constant times \(|\nabla U|\). Cutting it off near \(\rho=0\) gives compactly supported approximants converging in \(H^1\). [Whole-chamber phase-energy identity](../../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

The real profiles \(1,\cos\varphi,\sin\varphi\) give a three-dimensional strictly negative subspace in (1). The modes \(\rho\cos(2\varphi),\rho\sin(2\varphi)\) are the two actual independent eigenfunctions at one. The zero extensions into \(Q\) and min–max give \(N_C^{\le}(1)\le5\). Hence exactly three eigenvalues are strictly below one and the real eigenspace at one is precisely the span of the physical quadratures. The shifted form has compact-resolvent spectrum on \(C\) by extension into a containing disk.

## Exactly four sign domains exclude an interior critical phase

For any real \(s\), the quadrature \(W=\operatorname{Im}(e^{-is}U)\) equals \(\rho\sin(2\varphi-s)\). On the primitive phase circle its four successive open sign intervals have length \(\pi/2\). Each has nonempty preimage because \(\zeta\) covers the circle. A connected region where \(W\) has constant nonzero sign maps into just one interval. Thus \(W\) has at least four sign domains.

If there were five or more, take the signed restrictions of \(W\) to four of them, extended by zero. Each belongs to \(H^1_0(C)\). One can first restrict the positive or negative truncation away from zero to the selected component. Its support has positive clearance from that component's frontier, by continuity and the zero boundary values of the bounded chamber. Let the cutoff level decrease to zero in the form norm. Testing the weak eigenfunction equation against each sign restriction gives shifted energy zero. Distinct restrictions have disjoint nonzero sets and zero cross terms for both mass and energy. A nonzero combination of the four is orthogonal to the three strictly lower eigenfunctions. Equality of its Rayleigh quotient to one then makes it a threshold eigenfunction. It vanishes on the open fifth domain, violating unique continuation on connected \(C\). It follows that each of the four full preimages is connected. [Nodal restrictions and the Dirichlet index](../planar-prescribed-wave-index.md)

Suppose \(J(p)=0\) at some \(p\in C\). Choose \(s\) so \(e^{-is}U(p)>0\). Then \(W(p)=0\) and \(\nabla W(p)=0\), since \(\rho(p)>0\) and the phase gradient vanishes. The nontrivial analytic Helmholtz function \(W\) has a leading homogeneous harmonic term of degree \(m\ge2\) at \(p\). On sufficiently short radial spokes in cyclic order it has \(2m\) alternating signs, obtained from directions between successive zeros of that leading term. Take the neighborhood so small that the lifted primitive phase stays near its value at \(p\). All its positive spokes then lie in the same one of the four global sign intervals, and all negative spokes lie in the same adjoining interval.

Select two positive spokes with a negative spoke in each of the two angular gaps between them. Their tips are joined by a simple path in the connected positive preimage. Keep the segment from its last encounter with the first spoke before its first encounter with the second, up to that second encounter. This segment and the two spoke portions back to \(p\) form a Jordan curve. Except at \(p\) its points have \(W>0\). The connecting segment is compact and avoids \(p\), so sufficiently short pieces of the two chosen negative spokes lie on opposite sides of the curve. Their connected negative preimage would join them without meeting the curve, contradicting planar separation. Hence \(J\) has no interior stagnation. The separation takes place in the whole plane and applies equally to multiply connected chambers. [Related alternating-sector argument](228-simple-agreement.md)

## Measured reflection symmetry forces primitive winding

Suppose the far-field pattern, expressed about the center of the given disk, is invariant under reflection \(S\) in the incident axis. Reflection preserves the incident plane, so the reflected native obstacle is also a match. It fits in the same disk and therefore equals the native obstacle, by the two-small-obstacles uniqueness bound. The native field satisfies \(U\circ S=U\). If \(S(C)\ne C\), the two disjoint chambers inside the symmetric \(Q\) each supply a ground state and the two threshold quadratures, contradicting its five-mode count. Thus \(S(C)=C\). [Two-disk bound](206-native.md) · [Reflection of a matching pair](253-three-modes.md)

If \(g(C)=2\), the quotient \((\zeta\circ S)/\zeta\) is a continuous sign on the connected chamber. A connected reflection-invariant chamber meets the reflection axis, so that sign is \(+1\). The five modes used in (1) are all even. Their span has Rayleigh quotient at most one, contradicting the upper count of three even modes in \(Q\).

Under the same symmetry the conclusion also holds at a uniformly positive pressure on the opposite-cap component \(H_\epsilon\) from [the superlevel theorem](314-superlevel-winding.md). Use its cutoff \(\eta\) between \(\epsilon\) and \(b\) on \(H_\epsilon\). If reflection sent this component to a different one, each would carry three independent cutoff trials, using the ordinary full-phase frequencies \(0,\pm1\). Equations (2)–(5) of that note give maximal quotient below \(1+1/1024\) uniformly for sufficiently small \(\epsilon\). The two disjoint components would give six such trials. Therefore \(H_\epsilon\) is reflection invariant. If it had even winding, its half-phase would again be invariant by the fixed-axis argument. The five cutoff half-phase trials would then all be even and have quotient below \(1+1/1024\). The verified count at this enlarged threshold is still at most three even modes and two odd modes. Hence the uniformly positive-pressure component has winding subgroup \(\mathbb Z\) under measured reflection symmetry. [Parity certificate](310-opposite-caps.py)

The nonstagnation conclusion uses an even winding subgroup on the **whole** chamber. A winding-two subgroup on just one positive-pressure component can enlarge to \(\mathbb Z\) when paths at lower pressure become available. The symmetry argument treats the positive-pressure component directly. In the absence of symmetry, a stagnation in the forced chamber excludes winding two for the whole chamber and still permits a primitive winding. The index and nonstagnation conditions are attained by the abstract disk mode \(J_2(r)e^{2i\theta}\) on its punctured first nodal disk: removing the polar center leaves the Dirichlet spectrum unchanged. This is an angular-mode illumination. Whether two obstacles can actually agree for the prescribed plane in this radius range remains open.

## An even pressure component must reach three specified caps

Use the same true radius, obstacle class and incident wave as above. Center the scaled coordinates at the true disk center and take \(x_1\) along the incident direction. Let \(H=H_\epsilon\) be the opposite-cap component from [the positive-pressure theorem](314-superlevel-winding.md), at a threshold \(0<\epsilon\le\epsilon_*\) from that theorem. If the winding subgroup on **this component** is \(2\mathbb Z\), then \(H\) reaches all three open half-planes
\[
             x_2>2.65,\qquad x_2<-2.65,\qquad x_1>4.50 .
\]
All three concern the same connected set above the same pressure threshold. The following scaled areas also have simultaneous, uniform lower bounds:

| Cap in the measured exterior | Area of \(H\) in the cap |
|---|---:|
| \(x_2>2.50\) | \(>0.000099\) |
| \(x_2<-2.50\) | \(>0.000099\) |
| \(x_1>4.40\) | \(>0.000044\) |
| \(x_1>3.10\) | \(>0.004\) |

In physical coordinates multiply distances by \(k^{-1}\) and areas by \(k^{-2}\). Reflection symmetry of the datum is unnecessary. The direction of propagation distinguishes the forward cap.

Put \(s=1025/1024\). The five cutoff phase harmonics \(0,\pm1/2,\pm1\) on \(H\) have maximal quotient less than \(s\), by (2)–(5) of the positive-pressure theorem. In particular \(\lambda_5(H)<s\). For a unit normal \(v\) and plane height \(h\) put \(P=Q\cap\{v\cdot x<h\}\), taking polygon interiors. The mesh \(1/6\) cut-cell count through one on \(sP\) gives the following spectral bounds on \(P\).

| \(v\) | \(h\) | Mesh cells on \(sP\) | Upper bound \(m\) on \(N_P^{\le}(s^2)\) |
|---|---:|---:|---:|
| \((0,1)\) | \(53/20\) | 3420 | 4 |
| \((0,-1)\) | \(53/20\) | 3420 | 4 |
| \((1,0)\) | \(9/2\) | 3212 | 4 |
| \((1,0)\) | \(4\) | 3056 | 3 |

The computation dilates every defining plane of \(Q\) and the added plane by the same factor. All coefficients are rational. It uses the previously proved transfer from cell means to continuum Dirichlet mode counts and the integer inertia certificate. If the open \(H\) failed to enter any cap above its listed \(h\), it would be contained in the corresponding \(P\). Domain monotonicity would contradict \(\lambda_5(H)<s\). [Full verifier](315-fixed-caps.py) · [Cut-cell proof](178-cut-cells.md)

For the areas, fix \(t<h\), \(\ell=h-t\), and \(A=H\cap\{v\cdot x>t\}\). Set \(\chi=1\) through \(t\), let it fall linearly to zero at \(h\), and keep it zero afterwards. Write \(L_H\) for the Dirichlet Laplacian on \(H\). Take \(F\) spanned by its first five orthonormal eigenfunctions. Each \(f\in F\) of norm one satisfies \(\|L_Hf\|_2<s\). The zero extension of \(\chi f\) lies in \(H^1_0(P)\), by the zero-extension characterization on the Lipschitz polygon. Requiring \(\chi f\) to be orthogonal to the Dirichlet modes of \(P\) through \(s^2\) loses at most \(m\) dimensions. For a unit \(f\) in the remaining space put \(M_f=\int_A |f|^2\). The spectral lower bound on \(\chi f\) and the cutoff identity imply
\[
 s^2(1-M_f)\le s^2\|\chi f\|_2^2\le\|\nabla(\chi f)\|_2^2
 =\operatorname{Re}\langle\chi^2 f,L_H f\rangle
      +\int_H|\nabla\chi|^2 |f|^2
 <s+\ell^{-2}M_f.
\]
Choose \(5-m\) orthonormal such \(f\). The sum of their squared moduli is bounded pointwise almost everywhere by the spectral projector of \(L_H\) through \(s\). At heat time \(1/s\), free planar heat kernel domination bounds its diagonal by \(es/(4\pi)\). Summing the mass estimates and integrating the projector bound on \(A\) gives
\[
        |A|>\frac{4\pi(5-m)(s^2-s)}{e s\,\bigl(s^2+\ell^{-2}\bigr)}.
\]
Substitution gives the displayed area bounds. The verifier checks every rounding using \(\pi>3.1415\) and \(e<2.719\). A measured pressure component proposed to contain \(H\) must meet all these tests for the winding-two alternative. The entire argument also applies to the full chamber when its winding is two, taking \(H=C\) and using its exact fifth eigenvalue.

From the repository root, run the following with the repository's Python requirements installed.

~~~sh
python3 -IB scratchpad/unconditional-round/315-fixed-caps.py
~~~
