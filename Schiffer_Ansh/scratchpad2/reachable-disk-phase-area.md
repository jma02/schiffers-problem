# An area certificate from the continued traveling wave above the disk dipole threshold

For a candidate planar Jordan solid \(D\), let one real quadrature of its native total field have \(2s\) strictly alternating conormal signs around its wall. Reach a connected open region \(P\subset D\) of one strict sign of this same quadrature by nonvanishing inward continuation from the wall. Every strictly buried soft rival giving the same far-field column requires
\[
                 |D|>|P|+s\,\pi j_{0,1}^2/k^2.                 \tag{1}
\]
Indeed every point reached from the wall through nonzero native continuation is free for every such rival. A first contact with material would give a complex zero. Its real shell eigenfunction then has one nodal domain containing \(P\) and at least \(s\) other nodal domains, by the planar ordering of the \(2s\) signs. Each other domain costs \(\pi j_{0,1}^2/k^2\) in area by Faber–Krahn. The rival has nonempty material interior. This gives (1) regardless of its component count, inradius, location or the widths of its fluid passages. One may also use the area of a finite connected union of closed sign boxes with strict margins, by taking small open neighborhoods. [Reachability and shell sign count](reachable-phase-index-certificate.md)

For every \(7.0155\le k\le7.05\), the **actual unit-disk traveling-wave column** supplies fourteen such conormal signs and a single reached sign region disproving (1), uniformly over incidence. The minimum checked lower bound on \(|P|+7\pi(2.4048/k)^2-\pi\) is **0.00489458**. The upper endpoint exceeds \(j_{1,2}\) by more than \(0.0344\). The previous measured-sign argument only counts the domains. At \(k=7.02\), eight Faber–Krahn disks have total area below \(\pi\); the observed size of one domain supplies the missing area.

There is a geometry-only consequence for **noncircular analytic hosts of unbounded degree**. Fix \(M<\infty\). Normalize each Jordan host's exterior conformal map \(f\) by \(f(\infty)=\infty,\ f'(\infty)>0\). Assume that \(f\) is holomorphic on \(|w|>.44\) and bounded by \(M\) on \(.44<|w|<3\). There exists \(\delta(M)>0\) such that if the filled host has Hausdorff distance \(<\delta(M)\) from the closed unit disk, then every one prescribed incident plane identifies this host among **all** admissible planar soft solids throughout \(7.0155\le k\le7.05\). Each experiment uses one direction and its own far field. This statement computes the frequency band; the size of the shape neighborhood is qualitative. A finite certificate stated in (1) also works on an individual host without the conformal-map condition. The extension bound controls the host, with no extension or shape prior on its rivals. The [arbitrary-strip result](uniform-analytic-host-collar.md) gives clearance at the wall on any fixed strip. John's [bounded-degree theorem](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/bounded-degree-hausdorff-near-ellipses.md) has an algebraic complexity hypothesis.

## 1. A connected sign certificate with an area budget

Take the unit disk, incident direction \(d=(1,0)\), phase \(7\pi/16\), and \(u=\Re(e^{7\pi i/16}U)\). Put \(e_0=1,e_n=2\) for \(n\ge1\), \(H_n=J_n+iY_n\), and \(x=-\log r\). The exact real expansion is
\[
 \begin{split}
 u(r,\theta)&=\sum_{n\ge0} c_n(k) F_n(x,k)\cos(n\theta),\\
 c_n(k)&=\Re\bigl(e^{7\pi i/16}e_n i^{n+1}/H_n(k)\bigr),\\
 F_n(x,k)&=J_n(kr)Y_n(k)-Y_n(kr)J_n(k).
 \end{split}
\]
The Wronskian gives \(F_n(0)=0,\ F_n'(0)=2/\pi\). Thus the outward conormal has coefficients \(-2c_n/\pi\), and \(F_n''=(n^2-k^2e^{-2x})F_n\).

The [standalone Arb and integer verifier](reachable_disk_area_check.py) partitions the band into intervals of width at most .002. For each such closed interval it uses polar rectangles
\[
  i/400\le r\le(i+1)/400,\quad j\pi/720\le\theta\le(j+1)\pi/720,
  \qquad 180\le i<398,\quad484\le j<720 .
\]
Keep rectangles where the rigorously bounded \(u\) is strictly below \(-10^{-4}\). Find the component of side-adjacent rectangles containing the corner rectangle \(i=397,j=719\). On the whole radial segment \(\theta=\pi,\ 397/400\le r\le1\), the verified derivative \(u_x<-1\) gives access starting at the wall. Reflect the connected rectangle union across the incidence axis; its two copies meet along \(\theta=\pi\). Their full area equals the sum of \((2i+1)\pi/(400^2\cdot720)\) over the half-disk rectangles. For a perturbed host the same two geometric sets are used and the signs on **both** follow from closeness to the disk; the perturbed field requires no reflection symmetry.

Using the actual conormal, the verifier also obtains eight successive strictly alternating sample signs on the upper semicircle, each with absolute value greater than .00143. Reflection gives fourteen alternating cyclic samples on the disk. For example at \(k=7.02\) the eight indices in units of \(\pi/360\) are \(0,27,66,106,146,189,237,308\). The sampled phase is the same as in the area calculation.

For the tail \(n\ge60\), comparison of the positive radial initial-value solution with \(2\sinh(nx)/(\pi n)\) gives both \(0\le F_n\le(2/\pi)e^{nx}\) and \(0<F_n'\le(2/\pi)e^{nx}\): use the positive Green kernel for the constant \(n^2\) equation, or integrate \(0\le F_n''\le n^2F_n\). The order recurrence starting from \(Y_{60}(k)<Y_{59}(k)<0\) gives a factor at least \(120/k-1\) in \(|Y_n|\) for each later order. The interval program bounds the tails of the field, its \(x\)-derivative and the conormal by \(10^{-24}\) for \(r\ge.45\).

For each of the first sixty terms, the program evaluates ordinary Bessel functions at the midpoints of their real argument intervals. For either \(J_n\) or \(Y_n\), the state \((w,w'/M)\) over \([a,b]\) has max-norm growth bounded by \(\exp(M|z-z_0|)\) for \(M=2+(n+1)/a\), by Bessel's equation. Taylor's formula with the resulting second-derivative bound encloses its value everywhere on the interval. For a radial box the state \((F_n,F_n'/(n+k))\) obeys the same estimate with \(M=n+k\) in \(x\). Conormal samples use the exact first derivative of \(1/H_n(k)\) and interval bounds on that derivative, retaining cancellation in its Fourier sum. Each modal amplitude and cosine interval is rounded outwards to integers on the scale \(10^7\); the dot product with its propagated error uses signed 64-bit integers after a checked overflow bound. All stated area bounds are rounded down. \(J_0(2.4048)>0\) and \(J_1(t)\ge(t/2)(1-t^2/8)>0\) for \(0<t\le2.4048\) give \(j_{0,1}>2.4048\).

All eighteen frequency intervals passed. The separate uniform minima for the reached area, the conormal sign margin and the **paired** excess in (1) are respectively \(0.58688834,\ 0.00143240,\ 0.00489458\). The excess uses the area paired with its own frequency interval. The tail, normal segment and flood fill are checked anew for every interval. The quadrature and angular grids rotate with the incident direction.

## 2. Continuing an exterior conformal perturbation to a specified radial depth

Argue by compactness with a sequence of the stated hosts tending to the disk, waves \(k_j\to k\) in the band and \(d_j\to d\). The normalized exterior maps \(f_j\) converge to the identity on compact sets in \(|w|>1\) by kernel convergence of their exterior domains. Bounded holomorphic extension and Montel's theorem give the same convergence with all derivatives on compact subsets of \(|w|>.44\). In particular \(f_j\) embeds the compact real collar \(.45\le |w|\le1\) for all large \(j\), sends the inward part to the host interior and has area Jacobian \(1+o(1)\) there. This follows from stability of the identity embedding in \(C^1\); one may use a slightly larger compact collar first. The filled areas tend to \(\pi\) by \(C^1\) wall convergence.

Let \(V_j(r,\theta)=U_{D_j}(f_j(re^{i\theta}))\) in \(r>1\). Fix \(a=.81\) and take \(R\) large enough that \(R e^{-a}>3\), with \(k^2\) off the Dirichlet spectrum of \(1<r<R\). Such radii exist: for each integer angular order the radial Dirichlet determinant at fixed \(k\) has isolated zeros in \(R>1\). On the actual exterior this physical field satisfies
\[
          \Delta_{r,\theta} V_j+k_j^2|f'_j(re^{i\theta})|^2V_j=0,
                          \qquad V_j(1,\theta)=0 .
\]
At \(r=R\) its physical trace \(G_j(\theta)\) extends to \(|\Im\theta|\le a\) and converges there to the disk trace, with angular derivatives on every smaller strip. To see this use the outgoing Green representation for the scattered fields on the fixed circle \(|y|=2\). Their Cauchy traces there converge smoothly by ordinary exterior forward continuity, or the filled-Hausdorff convergence theorem. At complex \(\theta\) the characteristic target coordinates are \(z=f_j(Re^{i\theta})\) and \(\zeta=f_j^\#(Re^{-i\theta})\), where \(f^\#(w)=\overline{f(\bar w)}\). Each has modulus greater than \(2\). The continued squared distance is \((z-y)(\zeta-\bar y)\), and the branch of its logarithm is fixed continuously from the positive real distance. Concretely \(z\zeta/R^2\) remains close to 1; the other two factors have the convergent logarithms of \(1-y/z\) and \(1-\bar y/\zeta\). This gives uniformly bounded continuous outgoing layer kernels and their source derivatives on the strip. The incident plane is entire in these two characteristic coordinates.

For complex angular shift \(b\) solve a Dirichlet boundary-value problem on the fixed real annulus with outer trace \(G_j(\theta+b)\), inner trace zero, and multiplication coefficient
\[
 k_j^2 f_j'(r e^{i(\theta+b)})(f_j^\#)'(r e^{-i(\theta+b)}).
\]
Its two holomorphic-map arguments have radii in \([e^{-a},R e^a]\), compactly inside the available extension. The coefficient tends uniformly with its derivatives to \(k^2\) for \(|\Im b|\le a\). The constant-coefficient Dirichlet resolvent is bounded by the choice of \(R\); small bounded multiplication perturbations remain invertible. After lifting the boundary values, elliptic regularity on the fixed annulus gives convergence in \(C^1\) up to the inner circle, uniformly on closed smaller strips. The solution is holomorphic in \(b\) by the inverse formula for the bounded perturbation. For real \(b\) it equals the actual physical translate \(V_j(r,\theta+b)\) by uniqueness. Therefore the inward log-radial derivative
\[
                 h_j(\theta)=-\partial_r V_j(1,\theta)
\]
extends holomorphically and converges to the native disk value throughout \(|\Im\theta|\le.805\). This argument allows \(R\) to depend on the subsequential limit \(k\); compactness is sufficient for the one common host neighborhood.

Set \(x=-\log r\), \(T=.8\), and
\[
 Q_j(x,\theta)=k_j^2 e^{-2x}
 f'_j(e^{-x+i\theta})(f_j^\#)'(e^{-x-i\theta}).
\]
In the complex triangles \(0\le x\le T,\ |\Im\theta|\le T-x\) both map arguments have modulus at least \(e^{-T}>.44\). The solution with zero wall value and \(x\)-derivative \(h_j\) is the successive-substitution solution of
\[
 V_j(x,\theta)=\tfrac12\int_{-x}^{x} h_j(\theta+it)\,dt
 -\tfrac12\int_0^x\int_{-(x-s)}^{x-s}
            (Q_j V_j)(s,\theta+it)\,dt\,ds .                    \tag{2}
\]
This is d'Alembert's formula evaluated at imaginary angular displacement for \(V_{xx}+V_{\theta\theta}=-Q_j V\). Each use of the double integral multiplies the scalar Volterra majorant by convolution with \(x\sup|Q_j|\); its iterates converge on the whole fixed triangle by the factorial series for \(\cosh(x\sqrt{\sup|Q_j|})\). It gives uniform convergence of these fields to the disk continuation there. Differentiating the upper limits gives convergence of the real \(x\)-derivatives as well. On interior smaller triangles the functions are holomorphic in \(\theta\); the formula solves the PDE by differentiation and has the physical initial values. It is the continued native germ near the wall by analytic Cauchy uniqueness. The entire certified real collar, including its starting segment, is contained in \(0\le x\le-\log(.45)<T\).

## 3. Transfer to all rivals

For all large \(j\), the strict sign margins transfer the fourteen real boundary entries. The physical unit-normal derivative differs from the coordinate derivative by the positive factor \(1/|f'_j|\). The two connected copies of the certified area boxes keep their strict signs, including every shared side, after mapping by \(f_j\). The derivative remains strictly negative in the inward log coordinate on the marked starting segment for this quadrature. Thus the full union is reached from the wall by strict nonvanishing native continuation. Its physical area is \(1+o(1)\) times the computed lower bound. If the frequencies move between boxes, extract a fixed one of the finite collection and use its shared margin. Formula (1) gives the contradiction since \(|D_j|=\pi+o(1)\).

For completeness, nonnested competitors are eliminated by exterior stability. At every frequency the physical disk exterior has connected nonzero set by the [disk angular proof](../scratchpad/soft-disk-angular-fibers.md). Exterior chamber stability under convergence to that disk forces any equal-data competitor inside the close host. Planar same-side contact then gives equality for a touching competitor with a connected Jordan host, leaving only the strictly buried case just excluded. [Exterior containment under convergence](hausdorff-one-wave-near-disk.md) · [Same-side contact](../scratchpad/hard.md)

**What worked.** The large nodal domain is measured inside an analytic continuation of the actual traveling wave. The area of that one domain covers the deficit left by counting eight equal Faber–Krahn disks. A shifted exterior annulus and an inward Volterra calculation justify precisely the depth used in the physical computation.

**Where the estimate stops.** A coarse scan at \(k=7.5357\) did not supply enough excess area using this test. The numerical frequency window above does not give the same fixed band for every \(C^2\) host close to the disk solely in filled Hausdorff distance. Such closeness does not provide the required continuation down to radius .45. The theorem also gives no numerical value for \(\delta(M)\).
