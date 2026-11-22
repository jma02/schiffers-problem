# Planar hard walls with an inner natural circle

Let the true wall be a regular analytic Jordan curve. Its exterior conformal map \(f(t)=at+a_0+O(t^{-1})\), \(a>0\), extends single-valuedly and holomorphically to \(|t|>r\), where \(0<r<1\). Assume that \(f\) has no holomorphic continuation across any open subarc of \(|t|=r\). The rough boundary in this audit is the **inner parameter circle**. Rivals have the problem's \(C^2\) wall and connected exterior. The two source proofs give a shape-dependent positive threshold uniform in incident direction for uniqueness from one prescribed traveling wave against hard rivals. [Bounded-chart proof](hard-bounded-natural-boundary.md) and [general chart proof](hard-full-natural-boundary.md).

## Experiment 1. A pointwise proof about escaping lifts

Let \(t(s)\), \(s<1\), be a continuous curve in \(|t|>r\) with \(|t(s)|\to r\) and \(f(t(s))\to p\in\mathbb C\). If \(f\) is bounded in the open inner annulus, the limiting parameter is a single point. The following proof uses only the maximum principle and interior function values.

Write \(\zeta=r/t(s)\), so \(|\zeta|\to1\). The function \(g(\zeta)=f(r/\zeta)-p\) is holomorphic and bounded on a fixed inner collar of the unit circle. If \(\zeta(s)\) has multiple cluster points, choose a continuous lift of its argument. If bounded, the lift has a nondegenerate interval of cluster values. Pick \(\alpha<\beta\) strictly inside this interval with \(\beta-\alpha<2\pi\). Arbitrarily late portions of the curve cross from one chosen angle to the other. If unbounded above, take crossings between \(\alpha+2\pi n\) and \(\beta+2\pi n\) for \(n\to\infty\), with a reversed construction when unbounded below. Trim each crossing at its first arrival at the second side and last preceding visit to the first side.

Use coordinates \(x=\arg\zeta,\ y=-\log|\zeta|\) in \(Q=(\alpha,\beta)\times(0,b)\). Choose \(b>0\) so that \(M>\sup_Q|g|\) is finite. The crossing paths connect the two vertical sides and lie in \(0<y<\delta_n\) with \(\delta_n\to0\). They satisfy \(|g|\le\epsilon_n\to0\). In the application the target path can be chosen simple, so its lift and each crosscut are simple. In general a continuous path between two points contains a simple arc between those points. The component on the \(y=b\) side of each crosscut contains the whole rectangle \(b/2<y<b\) for large \(n\). Its boundary consists of the crosscut and portions of the two sides and \(y=b\), by the Jordan curve theorem.

Set \(\lambda=\pi/(\beta-\alpha)\) and

\[
v(x,y)=\frac{\sin(\lambda(x-\alpha))\sinh(\lambda(b-y))}{\sinh(\lambda b)}.
\]

It is harmonic, positive in \(Q\), bounded by one, and zero on the two sides and \(y=b\). On the boundary of the component,

\[
\log(|g|/M)+\log(M/\epsilon_n)v\le0.
\]

The subharmonic maximum principle gives the same inequality inside. At each fixed point of \(b/2<y<b\) it implies \(g=0\) on sending \(n\to\infty\), contrary to the identity theorem and exterior normalization. This proof requires just a uniform bound in the sector furnishing the repeated crossings.

The source's radial-limit proof also checks out. The pole at zero of \(B(\zeta)=\zeta(f(r/\zeta)-p)\) is removed and \(B(0)=ar\ne0\). The annulus bound and exterior normalization make \(B\in H^\infty(\mathbb D)\). Repeated **exact radial crossings** yield subsequences tending to zero on every radius over an interval. Existence of the full radial limit almost everywhere upgrades these subsequences there. Jensen bounds the means of the nonnegative \(\log(M/|B|)\) uniformly for \(M>\|B\|_\infty\), excluding a zero radial limit on an interval almost everywhere. Neither argument needs the lifted curve itself to approach nontangentially. Mere sequences approaching two boundary angles without one continuous terminal curve do not supply those crossings.

**What worked.** A pair of distinct cluster angles forces separating crosscuts along which the value approaches a single constant. The pointwise proof detects them even when the inner trace has no continuous arc. **Where it stops.** A bound on the fixed sector controls its vertical sides. The unbounded-chart theorem supplies a separate argument.

## Experiment 2. Continue from one accumulating physical lift

A strictly nested rival \(K\) leaves the true wall in its exterior \(E_K\). A point there outside the countable critical-value set can be joined to a physical starting point by a simple polygonal path in \(E_K\) avoiding these values. In an open disk two fixed endpoints outside a countable set can be joined through an intermediate vertex avoiding the countably many lines through either endpoint and an excluded point. Concatenate in overlapping disks and erase loops. Lift by local inversion from the physical sheet. At a finite first failure, an interior cluster point is regular and would continue the lift. Once the lift returns to a smaller inverse patch and the remaining physical path stays in its target disk, local inverse uniqueness locks the branch there. Infinity is excluded by the exterior normalization. All cluster points therefore lie on the inner circle. Experiment 1 gives \(t(s)\to t_0\) in the bounded case.

In independent variables \(z,w\), both the physical total field and its physical conjugate have holomorphic germs continued along compact paths in \(E_K\times E_K^*\), where the star on a set means complex conjugation. In a boundary layer representation the two source factors \(z-y,w-\bar y\) remain uniformly separated from zero, which continues the Hankel kernels along a finite polydisk cover. The holomorphic determinant \(J(z,w)\) of the two real phase gradients is a nonzero germ on every reached branch, since identity continues back and the determinant is nonzero somewhere on the physical sheet. [Physical rank computation](exposed-patches.md).

Use the last unit-circle crossing to start the final lift segment inside the unit circle. On it \(f(t)\in E_K\) and \(h(t)=f^*(1/t)\in E_D^*\subset E_K^*\), both open sets. Neumann data give \(J(f(t),h(t))=0\) at the true-wall germ and the identity continues along the graph. Its coordinates converge to \(p,h(t_0)\). A final bidisk lies inside the product. Once the path stays in that bidisk, the continued layer kernels have a fixed determination there irrespective of the preceding winding.

Since \(h'(t_0)\ne0\) by exterior univalence at \(1/\bar t_0\), \(J(z,h(t))\) is a nonzero analytic germ at \((p,t_0)\). Divide by the maximal pure power of \(t-t_0\). The remaining germ vanishes at \((p,t_0)\) by the incoming zeros and is nonzero as a function of \(z\) at \(t=t_0\). Weierstrass preparation gives a monic polynomial in \(z-p\) times a unit. Its distinct roots have convergent Puiseux expansions. After shrinking, the only possible local branching value is \(t_0\). The intersection of a small \(t\)-disk centered at \(t_0\) with \(|t|>r\) is simply connected, so each root has a holomorphic determination throughout this one-sided lens. One root agrees as a germ with \(f\) at a late lift point. The identity theorem gives equality on the entire lens, even if the graph was only known to stay in the final bidisk along the path. At neighboring circular edge points different from \(t_0\), this root extends through the circle, contradicting the full natural boundary.

**What worked.** A single accessible endpoint gives a finite analytic projection to the parameter. There is no boundary injectivity, local connectivity, or continuous trace assumption at the inner circle. **Where it stops.** An isolated Puiseux branch value can remain singular at \(t_0\) itself.

## Experiment 3. Check the auxiliary analytic estimates and the unbounded case

For \(Z=\bar d t+d/t\), the inner sheet maps to the open ellipse \(E\) minus its focal segment. On a common static streamline \(\Im Z=c\ne0\), substitution of the true-wall Schwarz relation into the second Neumann condition gives

\[
(b-G)F'-(b-G)'F=G'e-Ge'+c_0-q.
\]

Here \(F=f(t_-(Z))\), \(G=F^*(Z-2ic)\), and \(b,e,c_0,q\) are the source's reflected physical coefficients. The signs follow from \(2(H_Z-H_Z^*)=F'G-FG'\), with the conjugated argument shifted by \(2ic\). Just above \(c>0\), a subarc of \(\partial E\) lies inside \(E+2ic\), away from both slits. Unless \(b-G\) is identically zero, a point where it is nonzero gives a regular linear holomorphic ODE through that arc. Otherwise \(G=b\) on the connected overlap, giving continuation through the translated ellipse's boundary at a height just below \(c\). Both conclusions contradict the natural circle. Negative \(c\) follows by reversing the height direction.

If any open inner patch maps into the physical exterior, equality of inner and physical first-order coefficients there would imply \(Z_+=Z-iC\) with \(C\) real. Thus \(F(Z)=f(t_+(Z-iC))\). A horizontal segment at a height avoiding both slits continues this identity through \(\partial E\). Therefore a fixed point has strict first-order mismatch, and a compact path to it stays off the incidence diameter and avoids critical parameters. The fixed low-frequency expansion and rival-free collar force first contact with a rival. Tangent flow on that regular inverse patch produces precisely the excluded nonzero-height streamline. This argument is on compact analytic patches. If the inner map never enters the physical exterior, its image is contained in the bounded solid.

In the bounded-chart proof, the evaluation \(E_sQ=Q'(s)\mathbf1\) is uniformly bounded and strongly continuous on \(C^1\), sufficient for the linear ODE. \(J_sQ=\int_s^uQ(v)H'(v)\,dv\) has a uniformly bounded operator-norm derivative. The exponential substitution cancels the sole \(F'(s)\) coefficient and the transformed generator applied to \(\mathbf1\) is uniformly \(O(k^2)\). The scalar primitive integrates \(M(\xi)L_\xi(\xi,s)\) in \(\xi\) on a fixed disk, bounding the final characteristic integral without controlling the variation of \(F\). The reflected route has the same bounded regular coordinate and first path derivative. The required physical starting edge estimate uses a fixed true-wall analytic collar, separated layer kernels and a fixed characteristic rectangle. These bounds concern the fixed physical domain. The resulting \(U_k=1+o(1)\) throughout the inner annulus passes to the rival shell by the completed physical lifts. Its mean vanishes by the two Neumann conditions, which excludes a nonempty shell.

**What worked.** The unbounded case can be decided before approaching the inner circle. For a bounded chart both occurrences of the rough radial derivative are removed. **Where it stops.** Constants depend on the true chart. The argument establishes neither a uniform threshold across analytic approximants nor a result for rough physical true walls.

## Experiment 4. A bounded chart lacking any continuous inner arc

Choose distinct \(\xi_j\) dense on the unit circle and define

\[
S(z)=\exp\!\left[-\sum_{j\ge1}2^{-j}\frac{\xi_j+z}{\xi_j-z}\right],\qquad
f(t)=t+\epsilon\{S(r/t)-S(0)\}.
\]

The sum converges normally in the disk and its real part is positive, so \(0<|S|\le1\). At each atom \(\xi_j\), the radial modulus tends to zero since the \(j\)-th real Poisson term blows up and the others are nonnegative. A continuous extension to any boundary arc would vanish identically there by density. Schwarz reflection of the continuous zero trace would force \(S=0\). Thus \(f\) has a full natural circle with no continuous extension to any inner arc.

Fix \(r<\rho<1\). On \(|s|,|t|\ge\rho\) the divided difference of \(S(r/t)\) has absolute value bounded by \((r/\rho^2)\sup_{|z|\le r/\rho}|S'(z)|\), using the straight segment inside the \(z\)-disk. Choose \(\epsilon>0\) so that the perturbation's divided difference has modulus less than one. The outer map is then regular and univalent through its physical unit circle. For \(r<|t|<\rho\), its values have modulus at most \(\rho+2\epsilon\). The true wall encloses the disk of radius \(1-2\epsilon\) by homotopy from the unit circle. Reducing \(\epsilon\) so that \(\rho+2\epsilon<1-2\epsilon\) puts these inner points inside the true solid. The sheet \(\rho\le|t|<1\) lies inside by univalence of the entire exterior collar. Thus this bounded example has no exterior second preimage.

**What worked.** The bounded theorem applies to genuine failure of continuity on every inner arc, while the physical Jordan wall is regular. In this family the exterior second-preimage alternative is unavailable.

## Experiment 5. An all-frequency inverse and capacity bound

Suppose the inner chart is bounded and has the full natural circle above. For every fixed \(k>0\), any strictly nested equal-data obstacle \(K\Subset D\) forces the physical inverse \(\Phi_D=f^{-1}\) to extend as a univalent holomorphic map on the whole exterior \(E_K\), taking values of modulus greater than \(r\). In particular

\[
\operatorname{cap}(\overline K)\ \ge\ r\,\operatorname{cap}(\overline D).
\]

This applies when the outer wall is hard or soft and does not depend on the inner wall having the same type. In the soft case use the complexification of the physical total field itself for the nonzero holomorphic germ vanishing along the split wall. In the hard case use the two-gradient determinant from experiment 2. Only the physical properties supplied by equality of data and the boundary layer continuation are required of the inner problem.

Work on the sphere, including the point at infinity. Let \(X\) denote the component of \(f^{-1}(E_K\cup\{\infty\})\) in \(\{|t|>r\}\cup\{\infty\}\) containing infinity. It contains the whole closed exterior unit disk. Because the chart is bounded inside the unit circle, a sufficiently large finite physical point \(M\in E_D\) has exactly one preimage in the entire parameter domain, the physical preimage. Take \(M\) outside the countable set of finite critical values \(\mathcal V\).

For any \(p\in E_K\setminus\mathcal V\), choose a simple polygonal path from \(p\) to \(M\) in \(E_K\setminus\mathcal V\). Starting from any preimage \(t\in X\) of \(p\), the lift continues all the way to \(M\). To see this, prepend a finite path in \(X\) from the unit circle to \(t\), which exists by connectedness and openness. If the original lift fails, every interior cluster parameter over its regular endpoint would continue the lift and infinity cannot be a cluster point. This forces approach to the inner circle. The combined parameter path has a last unit-circle crossing before that approach, from which the holomorphic split wall identity can be transported on the terminal path. Experiments 1 and 2 exclude such escape. Thus all lifts end at the unique preimage of \(M\). Local uniqueness applied to the reverse path then gives **at most one** preimage in \(X\) of \(p\). Starting instead at the preimage of \(M\) gives **at least one**. In particular there are no critical points in \(X\): a local map of multiplicity two or more would supply two distinct preimages there over nearby targets outside the countable set.

For a target \(p\in\mathcal V\cap E_K\), choose the same type of path from \(M\) to \(p\) avoiding \(\mathcal V\) except at the endpoint. Its lift exists on the open path. If it clusters in the parameter interior, such a point belongs to \(X\), since it maps into open \(E_K\) and \(X\) is relatively closed in its full preimage. It is therefore regular by the preceding paragraph and the lift ends there. Otherwise infinity is again ruled out and experiments 1 and 2 exclude escape to the inner circle, including at these targets: their endpoint argument needs only \(p\in E_K\) once the curve tends to the circle. Two distinct preimages in \(X\) would give two local inverse branches and hence two distinct preimages at a nearby \(p'\notin\mathcal V\). Thus \(f:X\to E_K\cup\{\infty\}\) is a conformal bijection. This proof uses no assertion that removing a countable, possibly nondiscrete set preserves openness.

The compact complement \(L=\widehat{\mathbb C}\setminus X\) contains \(\{|t|\le r\}\). Transporting the exterior Green function with pole at infinity through \(f(t)=at+O(1)\) gives \(\operatorname{cap}(\bar K)=a\operatorname{cap}(L)\). Equivalently use conformal invariance of the Green function and its Robin constant at infinity. Monotonicity of logarithmic capacity gives the claimed bound since \(a=\operatorname{cap}(\bar D)\). No connectedness of the solid \(K\) is necessary. If \(K\) is disconnected, the conformal target remains the entire connected exterior, with all boundary components.

There is also a physical inclusion. Set \(P=\mathbb C\setminus f(\{|t|>r\})\), the set of all finite values omitted by the continued chart. The surjection \(f(X)=E_K\cup\{\infty\}\) implies \(P\subset\bar K\) for every such rival. With both walls soft the zero-extended shell eigenfunction is an admissible Dirichlet test on \(D\setminus P\), so \(k^2\ge\lambda_1(D\setminus P)\) is necessary. Indeed the common field on the smooth nonempty shell \(D\setminus\bar K\) belongs to \(H^1_0\) there and has Rayleigh quotient \(k^2\). Domain monotonicity gives the assertion without regularity on the boundary of \(P\). If the chart is globally univalent down to radius \(r\), the compact \(P\) is the entire inner continuum cut out by that chart and has capacity \(ar\).

**What worked.** Lifting toward one large value with a known unique preimage controls the entire accessible covering, even if critical values are dense. This strengthens ordinary path existence and yields a necessary condition at every positive frequency. **Where it stops.** Rivals with capacity near that of \(D\) satisfy this inequality. No unrestricted uniqueness claim at arbitrary frequency follows.
