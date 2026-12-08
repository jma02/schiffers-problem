# A single traveling plane can select either circular disk dipole

Let \(j=j_{1,1}\). Fix a planar unit-amplitude traveling plane, any \(k>0\), and a vector \(v\in\mathbb C^2\) with independent real and imaginary parts. There are strictly nested smooth sound-soft obstacles \(K_i\Subset W_i^\circ\) with connected exteriors such that \(W_i\) is a disk, \(k\,\mathrm{rad}(W_i)\downarrow j\), and, in coordinates scaled to the limiting unit disk,
\[
 U_{K_i}\longrightarrow c J_1(jr)\,v\cdot n(\theta)\quad\text{in }H^1(B_1),
 \qquad n(\theta)=(\cos\theta,\sin\theta),\quad c\ne0.                 \tag{1}
\]
Here the fields are zero-extended through their own material. There is no amplitude normalization of the physical fields. On every fixed nonempty open observation arc the \(L^2\) difference of the two far-field columns has exact order \(k\,\mathrm{rad}(W_i)-j\). The Lebesgue area of the smaller obstacle tends to zero and that of the larger tends to \(\pi(j/k)^2\).

In particular \(v=(1,\pm i)\) gives the two possible pure circular modes. Their quadratures have equal \(L^2\) norm and zero mutual inner product. Their normalized angular momentum \(\int\operatorname{Im}(\bar U\partial_\theta U)/\int |U|^2\) is \(\pm1\). All three quantities have the same limits for the physical fields in (1). Thus neither a uniform polarization defect nor a uniform far-field gap at the third disk eigenvalue follows from the original unit plane, even with this bulk amplitude information. Exact equality of the columns remains a separate question. Earlier two-opening constructions obtain an independent combination of the dipoles after normalization. The selection of its projective direction and the nonzero limiting amplitude at a controlled far-field cost use the two parameters below. [Two-window dipole construction, §8](../../Schiffer_Ansh/scratchpad/soft-outer-current-first-doublet.md) · [Diameter obstruction and local dipole model](../diameter-of-a-single-wave-ambiguity-chamber.md)

## Choosing positive window weights

Use the unit disk and incidence \(e^{izx_1}\), varying \(z\) to \(j\). At \(z=j\) let \(q(\theta)\) be the outward conormal of the exterior disk total. It is even by reflection, has degree zero, and has no zeros by the interval certificate for the disk conormal. It cannot have constant phase modulo \(\pi\), since a real quadrature would have zero Cauchy data and hence would vanish up to infinity. [Nonvanishing conormal certificate](../explicit-single-wave-margin-above-the-disk-dipole.md)

Let \(\ell:\mathbb C^2\to\mathbb C\) be a nonzero complex-linear functional with kernel \(\mathbb C v\). Its restriction to \(\mathbb R^2\) is invertible as a real map. Set \(w=q\ell(n)\), \(w'=q\bar\ell(n)\), where \(\bar\ell\) conjugates the coefficients. The curve \(w\) has degree \(+1\) or \(-1\) about zero. Thus its positive cone is all of \(\mathbb C\). There is a finite set of distinct angles with positive weights \(a_i\) such that
\[
           \sum_i a_i w_i=0,\qquad \sum_i a_i w'_i\ne0 .
\]
Otherwise any two positive representations of a vector by values of \(w\) would give the same sum of \(w'\): add to both a positive representation of the negative vector. This would define an additive positively homogeneous map on all of \(\mathbb C\), so \(w'=Aw+B\bar w\) for constants \(A,B\). Divide by \(\bar\ell(n)\) to get \(q=Aq\ell(n)/\bar\ell(n)+B\bar q\). Comparing angles \(\theta,-\theta\) forces \(A=0\), since the two ratios differ whenever these two real directions are linearly independent. Then \(q=B\bar q\), a contradiction. We may add an arbitrarily small positive balance supported at three angles whose \(w\)-values point in directions separated by \(2\pi/3\). After merging repeated sites the balance still has nonzero \(w'\) sum, and the values of \(w\) at two positive-weight sites span \(\mathbb C\) over \(\mathbb R\).

Write \(G(a)=\sum_i a_i n_i n_i^{\mathsf T}\), \(h(a)=\sum_i a_i n_i q_i\). The vector \(h(a)\) lies in \(\mathbb C v\) and is nonzero. The map
\[
       (L,a)\longmapsto\ell\big((I+2LG(a))^{-1}h(a)\big)
\]
vanishes at this choice with \(L=0\); its derivative in the two selected weights has real rank two. The implicit function theorem therefore gives a fixed small \(L>0\) and strictly positive weights, still denoted \(a_i\), such that
\[
            b=(I+2LG(a))^{-1}h(a)\ \in\mathbb C v\setminus\{0\}.       \tag{2}
\]

## The physical doublet at detuning proportional to aperture size squared

Use probability measure \(d\theta/(2\pi)\). On the unit circle remove one small open arc centered at each chosen site, retaining the remaining arcs as a Dirichlet screen. For an arc of half-width \(\delta\), let \(m(\delta)\) be the compliance of the integral functional on the supported trace space for the form \(2|D_\theta|\), namely its squared dual norm. The circle difference-quotient energy controls \(\delta^{-1}\|g\|_2^2\) on one arc. A fixed rescaled bump gives the reverse bound for the compliance, so \(m(\delta)\asymp\delta^2\). It is continuous in \(\delta>0\): pull the arc back by a smoothly varying circle diffeomorphism and use convergence of the kernel factors in the difference-quotient form relative to that form, and convergence of the integral functional. It tends to zero at zero. Thus for each small \(s>0\) choose half-widths with \(m(\delta_i)=s a_i\); all are of order \(\sqrt{s}\). [Restricted circle trace equation and estimates](../../Schiffer_Ansh/scratchpad/circular-screen-aperture.md)

Take \(z>j\) tending down to \(j\) so that \(s\lambda(z)\to L\), where \(\lambda(z)=zJ_1'(z)/J_1(z)\sim j/(z-j)\). For example \(z=j+js/L\) works. Thus \(s\) and \(z-j\) are comparable. Let \(P\) be the orthogonal projection to the two dipoles, \(Pg=2n\cdot\int ng\). The restricted equation for the circle trace is
\[
          (2|D_\theta|+B_z+\lambda(z)P)g=q_z .
\]
Here \(q_z\) is the closed disk's exterior total conormal and \(B_z\) is uniformly bounded on \(L^2\). Indeed the exact symbol is \(zJ_{|m|}'/J_{|m|}-zH_{|m|}^{(1)\prime}/H_{|m|}^{(1)}\), with all functions evaluated at \(z\). After subtracting the indicated dipole pole the low modes remain bounded, and the large-order expansion is \(2|m|+O(1/|m|)\) locally uniformly. Only the dipole orders resonate at \(j\). Principal coupling between different arcs has a smooth kernel. The positive term \(\lambda(z)P\) and the small relative form bound of the remainder give \(\|g\|_{H^{1/2}}=O(\sqrt{s})\), \(\|g\|_1=O(s)\). In detail the \(L^1\) norm on the union is at most \(C\sqrt{s}\) times the sum of the local energy norms. The \(L^2\)-bounded remainder has relative form norm \(O(\sqrt{s})\); the separated smooth coupling is \(O(s)\).

With the pole removed let \(T_z\) denote the inverse compressed to these arcs of \(2|D_\theta|+B_z\). For any bounded smooth \(f\) in a bounded \(C^1\) family and smooth test \(\varphi\),
\[
       s^{-1}\int\varphi T_z f-\sum_i a_i\varphi(\theta_i)f(\theta_i)\longrightarrow0 .
\]
Indeed the form differs from the direct sum of the individual principal forms by relative \(O(\sqrt{s})\). Both integral functionals have dual norms \(O(\sqrt{s})\), while replacing either smooth multiplier by its center value costs \(O(s)\) in that dual norm. The diagonal pairings of the constant functionals are exactly \(s a_i\).

Now put \(b_s=s^{-1}\int ng\). The trace equation reads \(g=T_z(q_z-2s\lambda(z)n\cdot b_s)\). Testing with \(n\) yields in the limit \(b_s\to b\) of (2), since \(q_z\to q\), \(b_s\) is bounded and \(I+2LG(a)\) is invertible. More generally \(g/s\) converges weakly as a finite measure to
\[
            \sum_i a_i\big(q_i-2L n_i\cdot b\big)\delta_{\theta_i}.    \tag{3}
\]
Its first angular moment is \(b\ne0\).

The interior disk solution's dipole term is \(2s\,J_1(zr)n\cdot b_s/J_1(z)\). All other modes have a uniformly bounded Dirichlet Poisson map from \(H^{1/2}\) to \(H^1\), by the disk resolvent restricted away from the isolated dipole eigenspace (or directly its other radial multipliers). Their total tends to zero in \(H^1\). The entire physical field in the disk therefore tends to
\[
               \frac{2L}{jJ_1'(j)}J_1(jr)\,n\cdot b .
\]
The pressure difference outside the disk is the outgoing Poisson extension of \(g\). Its far pattern divided by \(s\) converges in every fixed angular \(C^m\) norm to the far pattern induced by (3), because the circle-to-far kernel is smooth, with Fourier multipliers proportional to \(e^{-i\pi|m|/2}/H_{|m|}^{(1)}(z)\). The nonzero first moment ensures a nonzero first harmonic. The analytic pattern has positive \(L^2\) norm on every open arc.

Finally thicken the remaining screen arcs to disjoint smooth solid neighborhoods within distance \(\eta_s=o(s)\), chosen separately for each fixed \(s,z\). The zero-extended fields of shrinking thickenings converge strongly in \(H^1\) on a fixed reporting disk to the screen solution. Indeed the Dirichlet spaces converge by smooth compact test recovery away from the screen and weak closedness for containing thickenings. The limiting exterior is connected through the open windows; uniqueness and the outgoing truncated Gårding estimate give uniform bounds and then strong convergence by the variational energy identity. The same convergence controls every fixed far derivative. Choose the thickness so the \(H^1\) error is \(o(s)\); the exterior representation on a larger circle then gives \(o(s)\) in each fixed far derivative. Take the upper obstacle as a disk of radius \(1+2\eta_s\) containing the thickened screens strictly. Its far column changes from that of the unit disk by \(O(\eta_s)\) by the smooth disk series. Common dilation by \(z/k\) restores the prescribed fixed physical frequency \(k\) and leaves the limiting angular and aperture conclusions intact. A decreasing subsequence supplies the indicated monotonicity of the physical radii.
