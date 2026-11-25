# One prescribed wave distinguishes a finite radial coating from every sound-soft obstacle

Let \(n\ge2\), \(k>0\) and one incident direction be fixed. A nonzero compactly supported nonnegative bounded radial bulk potential has a full far field different from that of **every** bounded admissible sound-soft obstacle, of any shape and topology. The result includes radial finite positive measures, such as a finite-strength delta shell. It also holds if there is an inner Dirichlet core or collection of concentric Dirichlet screens, provided some nonzero finite coating extends beyond the outermost Dirichlet radius. The center of a putative competing obstacle is unrestricted. An uncoated outermost Dirichlet sphere itself produces the ordinary field of the filled ball.

The comparison rests on two independent facts. Squared-factorial decay of the angular channels forces any matching impenetrable obstacle to be a ball with the same center. In high angular degree a finite coating has the exponential rate of the Dirichlet ball at its outer support radius but a strictly smaller coefficient by a factor tending to zero. We prove the latter even for singular radial coatings.

## Large angular degree at the outer support

Place the center at zero. For a volume potential \(q(r)\) write \(d\sigma=q(r)r^{n-1}dr\). More generally \(d\sigma\) is a positive radial measure in this normalization, with finite mass away from any specified Dirichlet radii and from zero. The associated spatial measure uses ordinary sphere area \(dS(\omega)\) times \(d\sigma(r)\); in the finite-measure assertion it charges no sets of zero \(H^1\)-capacity. Suppose its outer support radius \(a>0\) has an inner annulus \([r_*,a]\), \(0<r_*<a\), with finite nonzero coating arbitrarily near \(a\) and containing no Dirichlet radii. The rest of the interior may carry additional radial positive terms and Dirichlet constraints. In the presence of inner screens the physical calculation may equivalently omit their inaccessible insides. It only uses the finite-energy exterior solution for high degree, for which the variational problem below is coercive.

For degree \(l\), on radial profiles define
\[
  Q_l(f)=\int_0^a (|f'|^2+[l(l+n-2)/r^2-k^2]|f|^2)r^{n-1}dr .
\]
Let \(\eta_\sigma(l)\) be \(a^{1-n}\) times the minimum of \(Q_l(f)+\int|f|^2d\sigma\) with \(f(a)=1\), enforcing the inner constraints; \(\eta_0(l)\) uses the unconstrained free problem. For all sufficiently large \(l\), these minima are well-defined by coercivity. Admissible tests exist by support in the outer annulus. The value is the **exterior-side logarithmic normal derivative** of the regular angular solution at \(a\), by the Euler equation and integration by parts. Including any surface atom at \(a\) in the energy gives precisely its conormal jump. Denote the free normalized minimizer by \(f_0\) and the other by \(f_\sigma\). With \(\alpha=(n-2)/2\), \(\nu=l+\alpha\), the former is \(r^{-\alpha}J_\nu(kr)\) normalized at \(a\). Its power series gives
\[
    f_0(r)=(r/a)^l(1+O(1/l)),\quad 0\le r\le a,\qquad
    \eta_0(l)=l/a+O(1/l).
\]
In the first estimate the factor after \((r/a)^l\) is uniform up to zero.

Write \(\delta_l=\eta_\sigma(l)-\eta_0(l)\). The exact variational identity
\[
         a^{n-1}\delta_l=Q_l(f_\sigma-f_0)+\int |f_\sigma|^2\,d\sigma         \tag{1}
\]
follows because \(f_\sigma-f_0\) has zero outer trace and \(f_0\) is the free minimizer. For an upper bound take the trial \(\chi f_0\), with a fixed smooth \(\chi=1\) near \(a\) and supported in the finite outer annulus. Its coating energy is bounded independently of \(l\); \(Q_l((1-\chi)f_0)=o(1)\) by exponential decay inside a smaller radius. The latter bound follows directly from the differentiated Bessel power series and integration of \(l^2 r^{2l+n-3}/a^{2l}\) up to a radius strictly smaller than \(a\). Thus \(\delta_l=O(1)\) even if the deeper material imposes Dirichlet conditions.

For any \(r_0\in(r_*,a)\), the ordinary one-dimensional Sobolev bound on \([r_0,a]\) and finiteness of its coating mass give \(\int_{[r_0,a]}|g|^2d\sigma\le C_{r_0}Q_l(g)\) for all large \(l\). Apply this to \(g=f_\sigma-f_0\) in (1). It gives \(a^{n-1}\delta_l\ge c_{r_0}\int_{[r_0,a]}|f_0|^2d\sigma\ge c'_{r_0}(r_0/a)^{2l}\), since this interval has positive mass. Sending \(r_0\uparrow a\) yields
\[
             0<\delta_l=O(1),\qquad \lim_{l\to\infty}\delta_l^{1/(2l)}=1 .
\]

Let \(j(r)=r^{-\alpha}J_\nu(kr)\) and \(h(r)=r^{-\alpha}H_\nu^{(1)}(kr)\). Normalize the outside angular response as \(j+\beta_l h\); all degrees of a traveling plane wave occur. The coefficient of a Dirichlet sphere of radius \(a\) is \(\beta_l^D(a)=-j(a)/h(a)\). Matching the logarithmic derivative gives
\[
       \frac{\beta_l}{\beta_l^D(a)}
       =\frac{\eta_0(l)-\eta_\sigma(l)}
              {h'(a)/h(a)-\eta_\sigma(l)} .
\]
The outgoing logarithmic derivative is \(-(l+n-2)/a+O(1/l)\) by fixed-argument Hankel asymptotics and the recurrence. Thus the modulus of this ratio tends to zero and its \(2l\)-th root tends to one. In particular the squared-factorial angular upper bound of the Dirichlet ball applies. [Large-order Bessel formulas](https://dlmf.nist.gov/10.19)

The same data distinguish a surface mass at \(a\) from a bulk coating. For fixed \(r_0\in(r_*,a)\) and \(g(a)=0\),
\[
 \sup_{[r_0,a]} |g|^2\le 2\|g'\|_{L^2(r_0,a)}\|g\|_{L^2(r_0,a)}
                  \le C Q_l(g)/l .
\]
In (1) apply the triangle inequality for the coating norm on this annulus and then Cauchy–Schwarz on the two terms. This gives \(\int_{[r_0,a]}|f_0|^2d\sigma\le(1+C/l)a^{n-1}\delta_l\). The upper cutoff proof, with \(0\le\chi\le1\) supported above \(r_0\), bounds \(a^{n-1}\delta_l\) by the same integral plus an exponentially small error. This error is negligible relative to any outer moment, by the positive mass arbitrarily near \(a\). Consequently
\[
 a^{n-1}\delta_l=(1+O(1/l))\int_{[r_0,a]}(r/a)^{2l}d\sigma(r)
                  \ \longrightarrow\ \sigma(\{a\}).
\]
Equivalently \(2l\,a^{n-2}\beta_l/\beta_l^D(a)\to\sigma(\{a\})\). For a bounded bulk coating continuous at its inner-side outer edge with \(q(a^-)>0\), the moment is asymptotic to \(q(a^-)a^n/(2l)\), giving \(\beta_l/\beta_l^D(a)\sim a^2q(a^-)/(4l^2)\).

## Elimination of an arbitrary competing wall

The exterior field continues on the punctured physical space and entire in the angle cosine and logarithmic radius; normal convergence on compact subsets follows from the coefficient bound. For a radial scatterer the two-variable angular-fiber argument precludes a joint-zero curve of nonconstant logarithmic radius for the native and conjugate determinations. Consequently on a real matching Dirichlet wall the radius is locally constant away from the center, by analytic-set local finiteness. To apply this to an arbitrary competing obstacle, equality first holds on the unbounded common exterior; the radial analytic continuation agrees with the competitor's physical field throughout its connected exterior punctured at the center. Traces then give the wall's simultaneous zeros. Each compact connected component of the competitor wall lies on a sphere centered at zero and must be that whole sphere, by equality of dimension and invariance of domain. Deleting a single point from a connected smooth hypersurface of dimension at least two preserves connectivity; a compact one-dimensional boundary component is a circle and has the same property. In either case it cannot contain the center since its remaining radius is positive and constant. Connectedness of the competitor's physical exterior and the one-sided nature of an admissible wall give a single centered ball. [Angular-fiber proof and its hypotheses](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

For a ball of radius \(b>0\), the same asymptotics give
\[
      \lim_{l\to\infty}\left|\beta_l^D(b)/\beta_l^D(a)\right|^{1/(2l)}
                         = b/a .
\]
Thus equality of the measured coefficients requires \(b=a\). At that radius the ratio of the two Dirichlet coefficients is one, contradicting the proved ratio tending to zero for the coating. This proves exact separation at any frequency and incidence. The same high modes show the nonzero coating's datum differs from the empty obstacle's zero field.

For a finite radial measure without an inner core, the direct comparison can be defined by the closed positive energy form \(\int|\nabla u|^2+\int|\tilde u|^2d\mu\) on a fixed ball with outgoing exterior coupling. A homogeneous outgoing solution has zero exterior asymptotic amplitude by the real flux identity. On each compact radial interval away from zero the separated value and radial flux obey a first-order integral system with finite measure coefficient, uniquely propagated inward from zero Cauchy data (the value is continuous, an atom jumps only the flux). Thus the homogeneous solution vanishes off zero, and hence as an energy function. Compact \(L^2\) embedding and the free-collar outgoing condition give existence by the usual coercive Fredholm argument. For bounded bulk potentials the ordinary transmission and scattering theory suffices throughout.

Finally fix a compact positive frequency band, a Mosco-compact family of regular admissible nonempty true solids in a fixed enclosure, and a bounded weak-* compact family of nonnegative radial \(L^\infty\) potentials with common bounded support and fixed center (including \(q=0\) is allowed). Then the two sets of single-wave far fields, compared at the **same** \(k,d\), have a strictly positive \(L^2\) separation uniformly on these parameters. A contrary sequence admits convergent subsequences of both geometries and illuminations. Regular Dirichlet limits give the true fields; the uniformly bounded potentials pass to the limiting outgoing variational equation by local strong \(L^2\) compactness. The limit fields would contradict exact separation, or ordinary nonvanishing of sound-soft scattering for \(q=0\). The same contradiction applies when either side is replaced by sound-soft candidates whose torsions approach the respective class, using hard-set Mosco recovery and the bounded-potential resolvent test. The estimate for compact classes is qualitative. [Torsion and physical forward convergence](bulk-potentials-and-one-wave-uniqueness.md)
