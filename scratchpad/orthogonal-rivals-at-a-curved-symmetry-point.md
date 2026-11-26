# An orthogonal rival at a curved symmetry point must follow the normal line

Let a planar real-analytic wall arc through \(p\) be invariant under reflection in its normal line at \(p\), and suppose the arc is not a straight segment. Its curvature at the point may vanish. If two linearly independent real Helmholtz germs at the same \(k>0\) vanish on the wall and on a second regular arc perpendicular to it at \(p\), the second arc lies on that normal line near \(p\). In particular, a circular zero arc can meet a second common zero arc orthogonally only along its radius. The second arc may initially be given as only a one-sided \(C^1\) arc. The same conclusion holds for two solutions smooth up to a \(C^\infty\) symmetric Dirichlet wall on its exterior side, provided the wall departs from its tangent at some finite order.

For an exposed orthogonal crossing of two sound-soft obstacles with the same traveling-wave far field, apply this conclusion to the native total field. A curved, locally mirror-symmetric arc therefore excludes **every** such orthogonal crossing in either of the following circumstances.

* The outward normal ray from \(p\) lies in the native exterior, as it does for a convex native obstacle.
* The connected native exterior is invariant under the same reflection, as it is at an axial point of a globally mirror-symmetric obstacle.

The rival can otherwise have arbitrary shape. No assumption on its curvature at the crossing is needed. The [fourth-order right-angle calculation](../Schiffer_Ansh/scratchpad/orthogonal-crossings.md) treats the lowest bending orders. The argument here detects a departure from the normal line at any finite order.

## What arbitrary curvatures determine at a right angle

There is also an intrinsic test without mirror symmetry. Orient the two tangent rays as the positive horizontal and vertical axes of an orthonormal frame, respectively. Denote signed curvatures by \(\kappa_x,\kappa_y\) and their oriented arclength derivatives by primes. At a common zero of two independent phases they satisfy
\[
 \kappa'_x=-3\kappa_x\kappa_y,\qquad \kappa'_y=3\kappa_x\kappa_y.
\]
Thus when the native curvature is nonzero, the native wall determines both the rival's curvature and its derivative there. In particular a curvature extremum of the native wall with nonzero curvature excludes an orthogonal rival with nonzero curvature, even if neither wall has a local symmetry.

Indeed take the normalized chart \(F(w)=w+bw^2+cw^3+O(w^4)\) from the [right-angle compatibility equations](../Schiffer_Ansh/scratchpad/orthogonal-crossings.md). They give straight coordinate axes to cubic geometric order and \(\partial_{xy}|F'|^2(0)=0\). Expanding the metric gives \(-12\Im c=0\). On the ray at \(\gamma\), differentiating the Euclidean curvature of \(F(t e^{i\gamma})\) gives \(\kappa_\gamma=2\Im(b e^{i\gamma})\) and \(\kappa'_\gamma=6\Im(c e^{2i\gamma})-6\kappa_\gamma\Re(b e^{i\gamma})\). Evaluation on both axes yields the displayed identities.

## Reference solutions at every even order

Place \(p=0\), take the normal line as the real axis and the tangent as the imaginary axis. The physical wall has a local graph \(x=h(y)\), where \(h\) is real analytic and even, \(h(0)=h'(0)=0\), and \(h\) has a first nonzero coefficient of even degree \(m\ge2\). The conformal chart
\[
 F_0(w)=w+h(-iw)
\]
has real coefficients, derivative one at zero, and takes the imaginary axis to the native wall and the real axis into its normal line. Write
\[
 F(w)=F_0(w)=w+a w^m+O(w^{m+1}),\qquad a\in\mathbb R\setminus\{0\},
 \qquad V_F=k^2|F'|^2 .
\]
The potential is even in \(y\). For every even \(s\ge2\), the equation \(\Delta W+V_FW=0\) has a real analytic solution vanishing on both axes with leading term \(r^s\sin(s\theta)\) after normalization. Give Cauchy data \(W(0,y)=0\), \(W_x(0,y)=y^{s-1}\) on the imaginary axis. Analytic Cauchy existence and uniqueness give a solution odd in \(y\). Its leading homogeneous term is harmonic and vanishes on the vertical axis. The normal derivative of each nonzero homogeneous harmonic vanishing there has a nonzero multiple of \(y^{j-1}\) in degree \(j-1\). This gives order exactly \(s\) and the claimed angular normalization.

We use these solutions to match Taylor coefficients. If a field and a linear combination of reference solutions agree through degree \(d-1\), their equations have identical forcing in degree \(d-2\), and both zero-arc conditions through degree \(d\) are evaluation on the axes, then the degree-\(d\) difference is harmonic and zero on both axes. It vanishes for odd \(d\). For even \(d\) subtract the corresponding reference solution times the unique leading coefficient. Thus any initial finite segment of such rows can be matched. This step accommodates the free harmonic coefficients at all earlier right-angle resonances.

## The first departure from the normal line

Any nonzero real phase vanishing on the two arcs has even order \(n\ge2\), with leading harmonic a real multiple of \(r^n\sin(n\theta)\). The leading angular zeros are simple. The analytic implicit-function theorem applied after division by \(r^n\) shows the second arc belongs to the unique analytic branch in the horizontal direction, also for a one-sided arc. Orient that ray towards positive \(x\). If it differs from the real axis, write its graph in the \(F_0\) chart as \(y=cx^l+O(x^{l+1})\) with \(l\ge2\), \(c\ne0\). Its angular departure begins with \(c r^{l-1}\). Normalize the phase's leading coefficient to one.

An odd \(l\) is impossible already for one phase. Match the reference rows through degree \(n+l-2\). The next difference is harmonic, vanishes on the vertical ray, and must have value \(-nc\) on the horizontal ray after division by \(r^{n+l-1}\). Its degree \(n+l-1\) is even. The values of an even-degree harmonic on those rays agree up to sign, a contradiction.

For even \(l\) denote the second graph by \(y=f(x)\) and let \(g(w)=(f(w)+f(-w))/2\) be its full even part. Use the conformal coordinate
\[
 G(w)=w+i g(w)=w+i c w^l+O(w^{l+1}).
\]
It preserves the imaginary axis and commutes with reflection in that axis. Its image of the real axis is the graph of \(g\). Thus the actual horizontal ray in the final chart \(F\circ G\) is either straight or has a first angular displacement of **even** order. Indeed the first nonzero term of \(f-g\), if any, has odd degree, and under a coordinate change tangent to the identity a leading graph difference of degree \(j\) keeps that degree and coefficient. Passing to the polar angle lowers the degree by one. The vertical ray remains exactly straight.

## Combining three families of reference germs

Put \(V_G=k^2|G'|^2\), \(V_* = k^2\), and \(V_\Sigma=V_F+V_G-V_*\). The potential \(V_G\) is even in \(x\), so it too has zero-axis germs of every even order, by prescribing an odd normal derivative on the *horizontal* axis. The constant potential has the same property. Let \(M=m+l\).

For each even \(s\ge2\), start with a flat-potential zero-axis germ \(W_*\) with leading term \(r^s\sin(s\theta)\). Choose zero-axis germs \(W_F,W_G\) of the same normalization for their respective potentials. By the reference matching just proved, add higher-order zero-axis germs of their own equations so \(W_F-W_*\) starts in degree at least \(s+m+1\), and \(W_G-W_*\) in degree at least \(s+l+1\). Indeed \(V_F-V_*=O(r^{m-1})\), \(V_G-V_*=O(r^{l-1})\). For \(S_s=W_F+W_G-W_*\) the exact residual is
\[
 (\Delta+V_\Sigma)S_s
 =(V_F-V_*)(W_G-W_*)+(V_G-V_*)(W_F-W_*)=O(r^{s+M}).
\]
Each \(S_s\) vanishes on both axes and has the specified leading harmonic. Consequently finite combinations of the \(S_s\) starting at order \(n\) allow arbitrary even harmonic corrections during reference matching, while their residual stays \(O(r^{n+M})\).

The true potential in the final chart is \(V=k^2|(F\circ G)'|^2\). Its difference from \(V_\Sigma\) starts in degree \(M-2\), with first term
\[
 E=k^2\left[
  2m(M-1)ac\,\Re(iw^{M-2})
 +2mlac\,\Re(-i w^{m-1}\bar w^{l-1})
 \right].
\]
To see this, write \(F=w+A\) and \(G=w+B\). The difference between \((F\circ G)'\) and \(1+A'+B'\) first comes from \((A'B)'\), whose leading term is \(i m(M-1)ac w^{M-2}\). Squaring the modulus and subtracting the two individual metrics minus one leaves twice its real part and \(2\Re(A'\overline{B'})\). Higher products have greater degree, including when \(m=l=2\).

If the horizontal ray had a first angular displacement \(b r^j\) with \(j<M\), then \(j\) is even. Match the true field with reference combinations through degree \(n+j-1\). This is possible since \(V-V_\Sigma\) cannot affect the field before degree \(n+M\). The difference at degree \(n+j\) is harmonic, zero on the vertical ray and \(-nb\) on the horizontal ray. Its even degree forces \(b=0\). Thus the horizontal angle is \(e r^M+O(r^{M+1})\), allowing \(e=0\).

## The first mixed term in the angular equation

Match the reference combinations through degree \(n+M-1\). At degree \(n+M\) the difference has Laplacian \(-E\,r^n\sin(n\theta)\). Its normalized endpoint values are \(-ne\) on the horizontal ray and zero on the vertical ray, where the normalizations divide by \(r^{n+M}\cos(n\gamma)\) at \(\gamma=0,\pi/2\).

For a forcing term \(-C\Re(i e^{it\theta})\sin(n\theta)\) after the radial factor is suppressed, a particular degree-\(n+M\) solution divided by \(\cos(n\gamma)\) at the endpoints has value
\[
 -\frac C2\cos(t\gamma)
 \left\{\frac1{(n+M)^2-(n+t)^2}
       -\frac1{(n+M)^2-(n-t)^2}\right\}.
\]
This follows by resolving the product into two angular harmonics. Let \(\sigma=\cos(M\pi/2)\) and subtract \(\sigma\) times the normalized horizontal trace from the normalized vertical trace. The free top harmonic cancels, as does the second term of \(E\) since \(\cos((m-l)\pi/2)=\sigma\). For the surviving \(t=M-2\), the two denominators are \(4(n+M-1)\) and \(4(M-1)(n+1)\), and \(\cos((M-2)\pi/2)=-\sigma\). Substitution gives
\[
 \boxed{\displaystyle e=\frac{k^2 m (M-2)ac}{2(n+1)(n+M-1)}.}
\]
Two independent phases supply two distinct even orders. If their leading orders agree, cancel the leading coefficient in one real linear combination. The right-hand side has strictly decreasing absolute value on those orders because \(ac\ne0\). The same geometric \(e\) cannot satisfy both equalities. This excludes every finite first departure of the analytic zero branch.

An independent Cartesian check expanded \(F=w-2w^m/5+w^{m+2}/7+3w^{m+4}/19\), \(G=w+5iw^l/7+iw^{l+2}/3\) with \(k^2=11/13\). In a field row \(P_d=\sum_j u_j x^j y^{d-j}\) above the leading order it set \(u_0=0\). For the coefficient \(s_j\) of \(x^j y^{d-2-j}\) in \(-[VP]_{d-2}\), the Laplace recurrence is \((j+2)(j+1)u_{j+2}=s_j-(d-j)(d-j-1)u_j\). It set \(u_1=3d-5\) at even degrees and chose \(u_1\) to cancel \(u_d\) at odd degrees. All earlier horizontal traces vanished. In degree \(d=n+M\), the computed \(-u_d/n\) agreed with the displayed value of \(e\) in all 80 exact rational cases with \(m,l\in\{2,4,6,8\}\) and \(n\in\{2,4,6,10,16\}\).

## Smooth physical walls and infinite-order contact

Suppose the native wall is \(C^\infty\), reflection symmetric near \(p\), and has a finite first nonzero graph coefficient of degree \(m\). The homogeneous Dirichlet phases are smooth up to the physical wall, and each nontrivial real combination has finite vanishing order by boundary strong unique continuation. Hence the argument producing two distinct orders still applies to their one-sided Taylor series. Near the outward normal, the sector lies on the physical side. After division by \(r^n\), the smooth implicit-function theorem at the simple angular zero supplies a unique smooth nodal branch on this ray, including its endpoint. Taylor expansion with integral remainder gives the required smoothness of the divided field for \(r\ge0\). [Banerjee and Garofalo, boundary vanishing order](https://arxiv.org/abs/1605.02363)

If the shared nodal branch had a first finite departure of degree \(l\) from the normal, the preceding calculation would apply verbatim to the finite Taylor coefficients. More explicitly, use an even Taylor polynomial for \(h\) in \(F_0\), and the even part of the Taylor polynomial for the second graph in \(G\). Take their degrees larger than \(m+l+2\). The native wall then agrees with the imaginary axis to more orders than are used in testing the endpoint values. A finite first graph difference keeps its degree under these tangent-to-identity substitutions. All other steps use the polynomial reference potentials and the one-sided Taylor rows of the actual physical solutions. Thus the shared branch agrees to every order with the normal.

To pass from infinite-order contact to an exact segment, reflect each real phase \(u\) in the normal line by \(S(x,y)=(x,-y)\). Its even part \(u+u\circ S\) is defined in the native exterior near \(p\) by local symmetry, solves the Helmholtz equation and has zero Dirichlet data on the native wall. Its trace on the normal ray is flat since the shared zero branch is flat relative to this ray and the derivatives of \(u\) are bounded near \(p\). Its derivative in the \(y\)-direction vanishes identically on the ray by reflection. Differentiating the Helmholtz equation as \(\partial_y^2u=-(\partial_x^2+k^2)u\) now gives every Taylor coefficient of the even part zero at \(p\). Boundary strong unique continuation makes it vanish identically near \(p\). Both phases therefore vanish on the exact normal ray, and uniqueness of the nodal branch in its tangent direction puts the rival on that ray. This smooth argument requires a finite first native bending order. It leaves open a nonstraight smooth native wall that is flat to all orders at the crossing.

## Passage to a physical wave

At an exposed crossing, equality of the full far fields gives equality of totals in the unbounded common exterior. Analytic Dirichlet boundary regularity through the native arc gives a single analytic germ whose traces vanish on both arcs. Its real and imaginary parts are independent: a real relation would propagate into the connected native exterior and would contradict the oscillation of the incident traveling wave and the decay of the scattered wave. [Physical crossing reduction](../Schiffer_Ansh/scratchpad/planar-lenses.md)

The local straight zero now continues on any unobstructed outward normal ray by analyticity, contradicting the incident wave's unit modulus there at infinity. Alternatively, on a globally reflection-symmetric native exterior with reflection \(S\), the local zero line implies \(U+U\circ S=0\) by zero Cauchy data on the line. This propagates to the whole exterior. On the same line sufficiently far away it gives \(U=0\), again impossible. A symmetric local patch with an obstructed normal and an asymmetric native exterior gives only the local straight-line conclusion. Other crossing angles and nested rivals require separate arguments.
